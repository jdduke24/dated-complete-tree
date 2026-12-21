# BSD 3-Clause License

# Copyright (c) 2025, Jonathan David Duke

# Redistribution and use in source and binary forms, with or without
# modification, are permitted provided that the following conditions are met:

# 1. Redistributions of source code must retain the above copyright notice, this
#    list of conditions and the following disclaimer.

# 2. Redistributions in binary form must reproduce the above copyright notice,
#    this list of conditions and the following disclaimer in the documentation
#    and/or other materials provided with the distribution.

# 3. Neither the name of the copyright holder nor the names of its
#    contributors may be used to endorse or promote products derived from
#    this software without specific prior written permission.

# THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
# AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
# IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
# DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE
# FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL
# DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR
# SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER
# CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY,
# OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
# OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.


"""Match accepted species in a taxonomy file to Open Tree Taxonomy (OTT) names.
Written mainly by Claude Sonnet 5.5.

Usage:
    from opentree_lookup import lookup_opentree_ids

    names = lookup_opentree_ids("Elasmobranchii.tsv", "col:scientificName", "col:status")
    # returns ["Carcharodon_carcharias_ott123456", ...]  Open Tree names of the matched accepted species

The input may be comma- or tab-separated (detected from the header line); the
output file uses the same delimiter. Only rows ranked as species are matched, and
only accepted species are written out, each with the best Open Tree match.

List mode: with species_column_name=None and status_column_name=None, the input is
taken to be a file with just a list of species names (one per line), all assumed to be
unique accepted names. The output then has the name plus the added columns below.

How matching works
------------------
* Accepted species and their synonyms are all looked up in Open Tree as ordinary
  names, by exact match (no fuzzy matching). Names that fail are retried with close
  Latin variants only: gender endings (huaanense / huaanensis) and diacritics
  (Mülleri / Muelleri, Acheloüs / Achelous). Subgenera in brackets are ignored.
* Each Open Tree name is used at most once. When several names resolve to the same
  Open Tree taxon, the closest wins: an accepted name beats a synonym, then an exact
  match beats a close variant, which beats a match through an Open Tree synonym, then
  higher TNRS score, same genus, and string similarity. Any remaining ties simply go to
  the earlier row.
* An accepted species that loses its first choice falls back to its next candidate.

Added output columns: "Open Tree name", "Open Tree match type" (a few fixed
categories, for filtering) and "Notes" (detail for variants, synonyms, duplicates).
"""


from __future__ import annotations

import argparse
import csv
import difflib
import json
import os
import re
import tempfile
import time
import unicodedata
from collections import Counter, defaultdict
from pathlib import Path

from opentree import OT

__all__ = ["lookup_opentree_ids", "detect_delimiter"]

# ---------------------------------------------------------------- settings --
DEFAULT_ACCEPTED_STATUSES = ("accepted", "provisionally accepted")
CONTEXT_PREFERRED, CONTEXT_FALLBACK = "All life", "All life"
ALLOWED_OT_RANKS = {"species", "no rank", "no rank - terminal", ""}   # Open Tree taxon ranks we accept
BATCH_SIZE = 500            # exact matching allows at most 10,000 names per request
RETRIES = 4
NOT_FOUND = "NA"
OUT_COLS = ["Open Tree name", "Open Tree match type", "Notes"]

# Column names recognised automatically when not given (case-insensitive).
RANK_COLUMNS = ["col:rank", "taxonRank", "rank"]
ID_COLUMNS = ["col:ID", "taxonID", "ID"]
PARENT_COLUMNS = ["col:parentID", "parentID", "acceptedNameUsageID", "parentNameUsageID"]
ACCEPTED_NAME_COLUMNS = ["ScientificName_accepted", "acceptedNameUsage", "col:acceptedScientificName"]

# Epithet endings that are interchangeable through Latin gender agreement.
# Longer endings are tried first so "-ensis" is not read as "-is".
ENDING_GROUPS = [
    ("us", "a", "um"),        # albus / alba / album
    ("is", "e"),              # facilis / facile; huaanensis / huaanense
    ("er", "era", "erum"),    # asper / aspera / asperum
    ("er", "ra", "rum"),      # niger / nigra / nigrum
    ("ior", "ius"),           # comparatives
]

SOURCE_OWN, SOURCE_SYNONYM = 0, 1   # an accepted name itself / one of its synonyms


# ------------------------------------------------------------- file format --
def detect_delimiter(path):
    """Tab, comma, semicolon or pipe, judged by the header line (quoted text ignored)."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        header = re.sub(r'"[^"]*"', "", f.readline())
    order = [",", "\t", ";", "|"]                 # comma wins a tie
    counts = {d: header.count(d) for d in order}
    best = max(order, key=lambda d: counts[d])
    if counts[best] == 0:
        raise ValueError(f"{path}: cannot detect the delimiter (no comma, tab, semicolon or pipe in the header)")
    return best


def _bom_and_newline(path):
    with open(path, "rb") as f:
        sample = f.read(65536)
    return sample.startswith(b"\xef\xbb\xbf"), ("\r\n" if b"\r\n" in sample else "\n")


_HEADER_WORDS = {"name", "names", "species", "taxon", "taxa", "scientific", "binomial"}


def _looks_like_binomial(line):
    words = re.sub(r"\([^)]*\)", " ", line).split()
    return len(words) >= 2 and words[0][:1].isupper() and words[1][:1].islower()


def _read_name_list(path, has_header, log):
    """A file of species names, one per line. Returns (column header, rows)."""
    with open(path, encoding="utf-8-sig", newline="") as f:
        lines = [ln.strip().strip('"').strip() for ln in f.read().splitlines()]
    lines = [ln for ln in lines if ln]
    if not lines:
        raise ValueError(f"{path} contains no names")
    if any(sep in ln for ln in lines[:20] for sep in ("\t", ",", ";")):
        raise ValueError(f"{path} looks like it has several columns; give species_column_name and "
                         f"status_column_name, or pass a file with one name per line")
    if has_header is None:
        has_header = (not _looks_like_binomial(lines[0])
                      or bool(_HEADER_WORDS & set(lines[0].lower().split())))
        log(f"First line {lines[0]!r} treated as a {'header' if has_header else 'species name'} "
            f"(override with has_header=True/False)")
    header = lines[0] if has_header else "ScientificName"
    names = lines[1:] if has_header else lines
    return header, [{header: n} for n in names]


def _atomic_write(path, writer, encoding="utf-8", newline=""):
    fd, tmp = tempfile.mkstemp(dir=os.path.dirname(os.path.abspath(path)), suffix=".tmp")
    with os.fdopen(fd, "w", newline=newline, encoding=encoding) as f:
        writer(f)
    os.replace(tmp, path)


def _find_column(fieldnames, candidates):
    lower = {f.lower(): f for f in fieldnames}
    for c in candidates:
        if c.lower() in lower:
            return lower[c.lower()]
    return None


# ------------------------------------------------------------ name handling --
def canon(name):
    """'Cancer (Xantho) Affinis' -> 'Cancer affinis' (subgenus dropped, epithet lower-cased)."""
    words = re.sub(r"\([^)]*\)", " ", name).split()
    return " ".join(words[:1] + [w.lower() for w in words[1:]])


def binomial(name):
    return " ".join(canon(name).split()[:2])


def norm(name):
    return " ".join(name.replace("_", " ").lower().split())


def ending_variants(name):
    head, _, epithet = name.rpartition(" ")
    if not head or not epithet:
        return []
    out = []
    for group in ENDING_GROUPS:
        for ending in sorted(group, key=len, reverse=True):
            if epithet.endswith(ending) and len(epithet) > len(ending):
                stem = epithet[:-len(ending)]
                out += [f"{head} {stem}{other}" for other in group if other != ending]
                break
    return [v for v in dict.fromkeys(out) if v != name]


_LIGATURES = {"æ": "ae", "œ": "oe", "ø": "o", "ß": "ss", "Æ": "Ae", "Œ": "Oe", "Ø": "O"}


def diacritic_variants(name):
    if name.isascii():
        return []

    def fold(s):
        s = "".join(_LIGATURES.get(c, c) for c in s)
        return "".join(c for c in unicodedata.normalize("NFKD", s) if not unicodedata.combining(c))

    umlauts = name
    for a, b in (("ä", "ae"), ("ö", "oe"), ("ü", "ue"), ("Ä", "Ae"), ("Ö", "Oe"), ("Ü", "Ue")):
        umlauts = umlauts.replace(a, b)
    return [v for v in dict.fromkeys([fold(name), fold(umlauts)]) if v != name and v.isascii()]


def variants(name):
    """[(variant string, kind)] for a name that had no exact hit."""
    return [(v, "diacritic") for v in diacritic_variants(name)] + [(v, "ending") for v in ending_variants(name)]


# ------------------------------------------------------------- Open Tree API --
def _resolve_context(log):
    def walk(x, found):
        if isinstance(x, str):
            found.add(x)
        elif isinstance(x, dict):
            for k, v in x.items():
                found.add(str(k))
                walk(v, found)
        elif isinstance(x, (list, tuple)):
            for v in x:
                walk(v, found)
    found = set()
    try:
        walk(OT.tnrs_contexts().response_dict, found)
    except Exception:
        pass
    for ctx in (CONTEXT_PREFERRED, CONTEXT_FALLBACK):
        if ctx in found:
            return ctx
    log(f"Warning: could not confirm Open Tree context names; using {CONTEXT_FALLBACK!r}")
    return CONTEXT_FALLBACK


def _fetch_batch(batch, context, log):
    """Exact TNRS match of a batch, retrying; splits the batch if it keeps failing."""
    for attempt in range(RETRIES):
        try:
            resp = OT.tnrs_match(batch, context_name=context, do_approximate_matching=False)
            if resp and resp.response_dict and "results" in resp.response_dict:
                return resp.response_dict["results"]
            problem = f"HTTP status {getattr(resp, 'status_code', None)}"
        except Exception as exc:       # network errors
            problem = repr(exc)
        log(f"  request failed ({problem}); retry {attempt + 1}/{RETRIES}")
        time.sleep(2 ** attempt)
    if len(batch) == 1:
        raise RuntimeError(f"Open Tree lookup failed repeatedly for {batch[0]!r}")
    mid = len(batch) // 2
    return _fetch_batch(batch[:mid], context, log) + _fetch_batch(batch[mid:], context, log)


class _Cache:
    """Lookup results saved to a JSON file, so an interrupted run can resume."""

    def __init__(self, path, context):
        self.path, self.context, self.data, self.warned = path, context, {}, False
        if path and os.path.exists(path):
            try:
                with open(path, encoding="utf-8") as f:
                    saved = json.load(f)
                if saved.get("context") == context:
                    self.data = saved["results"]
            except (OSError, ValueError, KeyError):
                pass

    def save(self, log):
        if not self.path:
            return
        try:
            _atomic_write(self.path, lambda f: json.dump({"context": self.context, "results": self.data}, f),
                          encoding="utf-8")
        except OSError as exc:
            if not self.warned:
                log(f"Warning: cannot write the lookup cache ({exc}); continuing without it")
                self.warned = True


def _lookup_names(names, context, cache, rank_rejects, log):
    """Exact-match `names`. Returns {name: [compact match dicts]}, filtered to species-level taxa."""
    todo = [n for n in dict.fromkeys(names) if n not in cache.data]
    for start in range(0, len(todo), BATCH_SIZE):
        batch = todo[start:start + BATCH_SIZE]
        found = {n: [] for n in batch}
        for result in _fetch_batch(batch, context, log):
            for m in result.get("matches", []):
                t = m["taxon"]
                found.setdefault(result["name"], []).append({
                    "score": m.get("score", 0.0), "is_synonym": bool(m.get("is_synonym")),
                    "name": t["name"], "ott_id": t["ott_id"], "rank": t.get("rank", "")})
        cache.data.update(found)
        cache.save(log)
        log(f"  looked up {min(start + BATCH_SIZE, len(todo))}/{len(todo)}")
    out = {}
    for n in names:
        keep = []
        for m in cache.data.get(n, []):
            if (m["rank"] or "") in ALLOWED_OT_RANKS:
                keep.append(m)
            else:
                rank_rejects[m["rank"]] += 1
        out[n] = keep
    return out


# ------------------------------------------------------------------ matching --
def _ott_label(m):
    return f"{m['name'].replace(' ', '_')}_ott{m['ott_id']}"


def _make_candidate(row, own_name, source, base, searched, kind, m, status):
    """One way of mapping accepted row `row` to Open Tree taxon `m`."""
    is_variant = searched != base
    is_accepted_name = norm(searched) == norm(m["name"])
    form = {(False, True): 0, (True, True): 1, (False, False): 2, (True, False): 3}[(is_variant, is_accepted_name)]
    if source == SOURCE_OWN:
        category = ["exact", f"{kind} variant", "synonym", f"{kind} variant synonym"][form]
    else:
        category = "via listed synonym"
    notes = []
    if source != SOURCE_OWN:
        notes.append(f"{status}: {base}")
    if is_variant:
        notes.append(f"{kind} variant {base} -> {searched}")
    if not is_accepted_name:
        notes.append(f"synonym of {m['name']}")
    return {
        "row": row, "own_name": own_name, "ott_id": m["ott_id"], "ott_name": _ott_label(m),
        "source": source, "form": form, "score": m["score"], "category": category,
        "notes": "; ".join(notes),
        "same_genus": norm(own_name).split()[0] == norm(m["name"]).split()[0],
        "similarity": difflib.SequenceMatcher(None, norm(own_name), norm(m["name"])).ratio(),
    }


def _candidate_key(c, with_row=True):
    """Lower is better:
    1. source - an accepted name beats any synonym when both resolve to the same Open Tree taxon
    2. form   - exact > close variant > exact Open Tree synonym > variant of an Open Tree synonym
    3. TNRS score (higher is better)
    4. same genus as the Open Tree name
    5. string similarity to the Open Tree name
    6. earlier row in the file
    """
    key = (c["source"], c["form"], -c["score"], not c["same_genus"], -c["similarity"])
    return key + (c["row"],) if with_row else key


# ---------------------------------------------------------------- public API --
def lookup_opentree_ids(input_file, species_column_name, status_column_name, *,
                        rank_column_name=None, id_column_name=None, parent_id_column_name=None,
                        accepted_name_column_name=None, output_file=None, context=None,
                        accepted_statuses=DEFAULT_ACCEPTED_STATUSES, species_rank="species",
                        cache_file=None, verbose=True, has_header=None):
    """Match the accepted species in `input_file` to Open Tree names; write them to a new file.

    Parameters
    ----------
    input_file, species_column_name, status_column_name
        The taxonomy (comma- or tab-separated, detected automatically), the column holding
        scientific names, and the column holding taxonomic status.
    rank_column_name
        Column holding taxonomic rank; only rows whose rank equals `species_rank` are used.
        Detected automatically from 'col:rank', 'taxonRank' or 'rank'. If there is no rank
        column, rows whose name is a two-word binomial are treated as species.
    id_column_name, parent_id_column_name
        How synonyms point to their accepted taxon in Catalogue of Life-style files: each
        synonym's parent ID is the ID of the accepted taxon (chains of synonyms are followed).
        Detected automatically from 'col:ID' / 'col:parentID' and similar names.
    accepted_name_column_name
        Alternative linking: a column giving each synonym's accepted name (e.g.
        'ScientificName_accepted'). Detected automatically; takes precedence over ID linking.
    output_file
        Default: '<input>_accepted_open_tree' beside the input, with the same extension.
    context
        Open Tree taxonomic context. Default: 'Vertebrates' if available, else 'Animals'.
    accepted_statuses
        Status values counted as accepted (case-insensitive). Everything else is a synonym.
    cache_file
        JSON file for lookup results (default beside the input; False to disable).

    List mode: set species_column_name=None and status_column_name=None (both) for a file
    that is just a list of species names, one per line, assumed to be unique accepted names.
    `has_header` says whether the first line is a column heading (default: guessed). The
    output delimiter is a tab for .tsv, .tab and .txt files and a comma otherwise.

    Returns a list of the Open Tree names with ids (e.g. 'Gorilla_gorilla_ott417965') of the
    accepted species that were matched, in file order. It is shorter than the number of
    accepted species when some had no match. The full results are in the output file.
    """
    log = print if verbose else (lambda *a, **k: None)
    if (species_column_name is None) != (status_column_name is None):
        raise ValueError("give both species_column_name and status_column_name, or set both to None "
                         "for a file that is only a list of species names")
    list_mode = species_column_name is None
    input_path = Path(input_file)
    has_bom, newline = _bom_and_newline(input_path)

    if list_mode:
        delimiter = "\t" if input_path.suffix.lower() in (".tsv", ".tab", ".txt") else ","
        list_header, rows = _read_name_list(input_path, has_header, log)
        fieldnames = [list_header]
        for r in rows:
            r["_status"] = "accepted"
        log(f"{input_path.name}: list of {len(rows)} names; output will be "
            f"{'tab' if delimiter == chr(9) else 'comma'}-separated")
    else:
        delimiter = detect_delimiter(input_path)
        log(f"{input_path.name}: {'tab' if delimiter == chr(9) else repr(delimiter)}-separated")
        with open(input_path, newline="", encoding="utf-8-sig") as f:
            reader = csv.DictReader(f, delimiter=delimiter, restkey="_extra", restval="")
            fieldnames = [c for c in reader.fieldnames if c not in OUT_COLS]   # drop columns from an earlier run
            rows = list(reader)

    def pick(explicit, candidates, label):
        if explicit is not None:
            if explicit not in fieldnames:
                raise ValueError(f"{label} column {explicit!r} not found. Columns: {fieldnames}")
            return explicit
        return _find_column(fieldnames, candidates)

    if list_mode:
        name_col, status_col = list_header, "_status"
        rank_col = id_col = parent_col = accname_col = None
        accepted_values = {"accepted"}
    else:
        name_col = pick(species_column_name, [], "species")
        status_col = pick(status_column_name, [], "status")
        rank_col = pick(rank_column_name, RANK_COLUMNS, "rank")
        id_col = pick(id_column_name, ID_COLUMNS, "ID")
        parent_col = pick(parent_id_column_name, PARENT_COLUMNS, "parent ID")
        accname_col = pick(accepted_name_column_name, ACCEPTED_NAME_COLUMNS, "accepted name")
        accepted_values = {s.lower() for s in accepted_statuses}
    species_rank = species_rank.lower()

    def status_of(r):
        return (r[status_col] or "").strip().lower()

    if list_mode:
        def is_species(r):
            return True                                  # every listed name is an accepted species
    elif rank_col:
        def is_species(r):
            return (r[rank_col] or "").strip().lower() == species_rank
    else:
        log("Warning: no rank column found; treating rows whose name is a two-word binomial as species")

        def is_species(r):
            return len(canon(r[name_col]).split()) == 2

    # ---- accepted species, and the synonyms linked to each
    accepted_idx = [i for i, r in enumerate(rows) if is_species(r) and status_of(r) in accepted_values]
    accepted_set = set(accepted_idx)
    skipped = Counter()
    synonyms_of = defaultdict(list)                      # accepted row -> [(source, name, status)]

    if accname_col:
        link_mode = f"accepted-name column {accname_col!r}"
        by_binomial = defaultdict(list)
        for i in accepted_idx:
            by_binomial[norm(binomial(rows[i][name_col]))].append(i)
        redirect = {}
        for r in rows:
            if status_of(r) not in accepted_values and r[accname_col] not in ("", "NA"):
                redirect.setdefault(norm(binomial(r[name_col])), r[accname_col])

        def targets_of(r):
            target = r[accname_col]
            if target in ("", "NA"):
                return None
            key, seen = norm(binomial(target)), set()
            if key == norm(binomial(r[name_col])):
                return None                              # a name pointing at itself
            while key not in by_binomial and key in redirect and key not in seen:
                seen.add(key)                            # follow synonym -> synonym links
                key = norm(binomial(redirect[key]))
            return by_binomial.get(key)
    elif id_col and parent_col:
        link_mode = f"{parent_col!r} -> {id_col!r}"
        index_by_id = {r[id_col]: i for i, r in enumerate(rows) if r[id_col]}

        def targets_of(r):
            seen, cur = set(), r[parent_col]
            while cur and cur not in seen:
                seen.add(cur)
                j = index_by_id.get(cur)
                if j is None:
                    return None
                if j in accepted_set:
                    return [j]
                if status_of(rows[j]) in accepted_values:
                    return None                          # points at an accepted taxon that is not a species
                cur = rows[j][parent_col]                # a synonym of a synonym: keep following
            return None
    else:
        link_mode = None
        if not list_mode:
            log("Warning: no way to link synonyms to accepted names was found (need an accepted-name "
                "column, or ID and parent ID columns); only accepted names will be looked up")

        def targets_of(r):
            return None

    if link_mode:
        log(f"Synonyms linked through {link_mode}")
        for r in rows:
            status = status_of(r)
            if status in accepted_values:
                continue
            if not is_species(r):
                skipped["not species rank"] += 1
                continue
            name = canon(r[name_col])
            if len(name.split()) != 2:
                skipped["not a binomial"] += 1
                continue
            targets = targets_of(r)
            if not targets:
                skipped["no accepted species to attach to"] += 1
                continue
            for i in targets:
                synonyms_of[i].append((SOURCE_SYNONYM, name, r[status_col].strip()))

    base_names = {i: canon(rows[i][name_col]) for i in accepted_idx}
    to_lookup = list(dict.fromkeys(list(base_names.values()) +
                                   [n for syns in synonyms_of.values() for _, n, _ in syns]))
    log(f"{len(accepted_idx)} accepted species; {sum(len(v) for v in synonyms_of.values())} synonym names "
        f"linked to them; {len(to_lookup)} distinct names to look up")
    if skipped:
        log("Rows not used as synonyms:", dict(skipped))

    # ---- Open Tree lookups: exact first, then close Latin variants for names with no hit
    context = context or _resolve_context(log)
    log(f"Open Tree context: {context}")
    if cache_file is None:
        cache_file = input_path.with_name(input_path.stem + "_tnrs_cache.json")
    cache = _Cache(cache_file or None, context)
    rank_rejects = Counter()

    log("Pass 1: exact lookup")
    hits = _lookup_names(to_lookup, context, cache, rank_rejects, log)
    unmatched = [n for n in to_lookup if not hits[n]]
    log(f"Pass 2: close Latin variants for {len(unmatched)} names with no match")
    variants_of = {n: variants(n) for n in unmatched}
    variant_names = list(dict.fromkeys(v for vs in variants_of.values() for v, _ in vs))
    variant_hits = _lookup_names(variant_names, context, cache, rank_rejects, log) if variant_names else {}

    def hits_for(name):
        if hits[name]:
            return [(name, None, m) for m in hits[name]]
        return [(v, kind, m) for v, kind in variants_of[name] for m in variant_hits.get(v, [])]

    # ---- candidates per accepted species
    candidates = {}
    for i in accepted_idx:
        own = base_names[i]
        cands = [_make_candidate(i, own, SOURCE_OWN, own, s, k, m, "accepted") for s, k, m in hits_for(own)]
        for source, name, status in synonyms_of.get(i, []):
            cands += [_make_candidate(i, own, source, name, s, k, m, status) for s, k, m in hits_for(name)]
        best = {}                                        # best candidate per Open Tree taxon
        for c in sorted(cands, key=_candidate_key):
            best.setdefault(c["ott_id"], c)
        candidates[i] = sorted(best.values(), key=_candidate_key)

    # ---- species whose best candidates tie between different taxa are left unmatched
    result = {}                                          # row -> (Open Tree name, category, notes)
    competing = []
    for i in accepted_idx:
        cs = candidates[i]
        if not cs:
            result[i] = (NOT_FOUND, "none", "")
        elif len(cs) > 1 and _candidate_key(cs[0], False) == _candidate_key(cs[1], False):
            tied = [c["ott_name"] for c in cs if _candidate_key(c, False) == _candidate_key(cs[0], False)]
            result[i] = (NOT_FOUND, "ambiguous", "equally good matches: " + ", ".join(tied))
        else:
            competing += cs

    # ---- each Open Tree taxon goes to its closest claimant; losers fall back to their next candidate
    winner_of = {}                                       # ott_id -> candidate
    ott_name_of = {}                                     # row -> its Open Tree name, e.g. Gorilla_gorilla_ott417965
    first_choice_lost = {}                               # row -> (its first candidate, winner of it)
    for c in sorted(competing, key=_candidate_key):
        i = c["row"]
        if i in result:
            continue
        if c["ott_id"] in winner_of:
            first_choice_lost.setdefault(i, (c, winner_of[c["ott_id"]]))
            continue
        winner_of[c["ott_id"]] = c
        ott_name_of[i] = c["ott_name"]
        notes = c["notes"]
        if i in first_choice_lost:
            lost, w = first_choice_lost[i]
            extra = f"first choice {lost['ott_name']} kept for {w['own_name']}"
            notes = f"{notes}; {extra}" if notes else extra
        result[i] = (c["ott_name"], c["category"], notes)
    for i, (lost, w) in first_choice_lost.items():
        if i not in result:
            result[i] = (NOT_FOUND, "duplicate", f"{lost['ott_name']} kept for {w['own_name']} ({w['category']})")

    # ---- write the accepted species only, in the input's delimiter and encoding
    out_rows = []
    for i in accepted_idx:
        ott_name, category, notes = result[i]
        out_rows.append({**{c: rows[i][c] for c in fieldnames},
                         OUT_COLS[0]: ott_name, OUT_COLS[1]: category, OUT_COLS[2]: notes})
    used = [r[OUT_COLS[0]] for r in out_rows if r[OUT_COLS[0]] != NOT_FOUND]
    assert len(used) == len(set(used)), "Open Tree names are not unique"

    if output_file is None:
        output_file = input_path.with_name(f"{input_path.stem}_accepted_open_tree{input_path.suffix}")
    output_file = Path(output_file)

    def write(f):
        w = csv.DictWriter(f, fieldnames + OUT_COLS, delimiter=delimiter, lineterminator=newline)
        w.writeheader()
        w.writerows(out_rows)
    _atomic_write(output_file, write, encoding="utf-8-sig" if has_bom else "utf-8")

    counts = Counter(r[OUT_COLS[1]] for r in out_rows)
    log(f"\nWrote {output_file}: {len(out_rows)} accepted species, {len(used)} with a unique Open Tree name")
    for category, n in counts.most_common():
        log(f"  {category}: {n}")
    if rank_rejects:
        log("Open Tree matches ignored because of taxon rank:", dict(rank_rejects))
    return [ott_name_of[i] for i in accepted_idx if i in ott_name_of]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Match accepted species to Open Tree names.")
    ap.add_argument("input_file")
    ap.add_argument("species_column_name", nargs="?",
                    help="omit this and the status column for a file that is just a list of names")
    ap.add_argument("status_column_name", nargs="?")
    ap.add_argument("--has-header", dest="has_header", action=argparse.BooleanOptionalAction,
                    help="list mode only: whether the first line is a heading (default: guessed)")
    ap.add_argument("--rank-column", dest="rank_column_name")
    ap.add_argument("--id-column", dest="id_column_name")
    ap.add_argument("--parent-id-column", dest="parent_id_column_name")
    ap.add_argument("--accepted-name-column", dest="accepted_name_column_name")
    ap.add_argument("-o", "--output", dest="output_file")
    ap.add_argument("--context")
    args = ap.parse_args(argv)
    lookup_opentree_ids(**vars(args))


if __name__ == "__main__":
    main()
