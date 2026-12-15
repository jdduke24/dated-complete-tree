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


import re


tx_levels = {
                # need some value for these, though they should be overwritten during loading and annotation depending on
                # whether in plants (plant[sub]section) or animals (animal[sub]section)
                'section': 999,
                'subsection': 999,
                # no information, could be anywhere, assume not superior to anything
                'no rank':-2,
                'mrca':-1,
                # these are leaf ranks - all below species
                'no rank - terminal':1,
                'varietas':2,
                'variety':2,
                'forma':2,
                'infraspecificname':2,
                'subspecies':2,
                # species
                'species':3, 'species (promoted)':3, 'species (imputed)':3, 'species subgroup':4, 'species group':5,
                # section in plants
                'plantsubsection':6, 'plantsection':7,
                # genus
                'subgenus':8, 'genus':9,
                # tribe
                'subtribe':10, 'tribe':11, 'supertribe':12,
                # family
                'subfamily':13, 'family':14, 'superfamily':15,
                # section in animals
                'animalsubsection':16, 'animalsection':17,
                # order
                'parvorder':18, 'infraorder':19, 'suborder':20, 'order':21, 'superorder':22,
                # cohort
                'subcohort':23, 'cohort':24,
                # class
                'infraclass':25, 'subclass':26, 'class':27, 'superclass':28,
                # phylum
                'infraphylum':29, 'subphylum':30, 'phylum':31, 'superphylum':32,
                # kingdom
                'infrakingdom':33, 'subkingdom':34, 'kingdom':35,
                # domain
                'domain':36
            }


name_regex = []

normal_name = r"[A-Za-z×ëäöﬂæ«\-\[\]]"

anything = r"[A-Za-z0-9αβγδεμθ\.,/&#?=:()<>+*_\[\]\-]"

ottid = r"(ott[0-9]+)"

# 0. standard name with x to indicate hybrid: x_Genus_species_ott1234.
name_regex.append("^x_(" + normal_name + "+)_(" + normal_name + "+)_" + ottid + "$")

# 1. hybrid
name_regex.append("^(" + normal_name + "+)_x_(" + normal_name + "+)_" + ottid + "$")

# 2. hybrid
name_regex.append("^(" + normal_name + "+)_×[_]?(" + normal_name + "+)_" + ottid + "$")

# 3. uncultured with sp. at end: uncultured_BL#AH_sp._ott1234. Use whole name as species; whole name without sp. as genus.
name_regex.append("^[Uu]ncultured_(?:Candidatus_)?(" + anything + r"+)_(sp\.)_" + ottid + "$")

# 4. uncultured without sp. at end: uncultured_BL#AH_ott1234. Use whole name as both species and genus.
name_regex.append("^[Uu]ncultured_(" + anything + "+)_" + ottid + "$")

# 5. unidentified: unidentified_BL#AH_ott1234. Use whole name as both species and genus.
name_regex.append("^[Uu]nidentified_(" + anything + "+)_" + ottid + "$")

# 6. standard name with Candidatus: Candidatus_Genus_species_ott1234. Use genus name and species name as given.
name_regex.append("^[Cc]andidatus_(" + normal_name + "+)_(" + normal_name + "+)_" + ottid + "$")

# 7. weird name with Candidatus: Candidatus_BLAH#AS_121_ott1234. Use whole name as both species and genus.
name_regex.append("^[Cc]andidatus_(" + anything + "+)_" + ottid + "$")

# 8. anything with cf., sp., aff., nr. at start of name. Use normal name part as genus, whole name without cf as species.
name_regex.append(r"^(cf\.|sp\.|aff\.|nr\.)_(" + normal_name + "+)_(" + anything + "+)_" + ottid + "$")

# 9. any other name that starts with lower case: use whole name as genus and species ("do no harm")
name_regex.append("^([a-z].*)_" + ottid + "$")

# 10. genus only with sp. at end: Genus_sp._ott1234. Use whole name as species; whole name without sp. as genus.
name_regex.append("^(" + normal_name + r"+)_(sp\.)_" + ottid + "$")

# 11. standard name: Genus_species_ott1234. Use genus name and species name as given.
name_regex.append("^(" + normal_name + "+)_(" + normal_name + "+)_" + ottid + "$")

# 12. with subspecies: Genus_species_subspecies_ott1234. Use genus name and species name as given.
name_regex.append("^(" + normal_name + "+)_(" + normal_name + "+)_(" + normal_name + "+)_" + ottid + "$")

# 13. with variety/forma/subsp: Genus_species_var._subspecies_ott1234. Use genus name and species name as given.
name_regex.append("^(" + normal_name + "+)_(" + normal_name + r"+)_(var\.|f\.|subsp\.)+_(" + anything + "+)_" + ottid + "$")

# 14. genus only: Genus_ott1234. Use genus name as both species and genus
name_regex.append("^(" + normal_name + "+)_" + ottid + "$")

# 15. anything with cf., sp., aff., nr. in name. Use whole name as species; whole name without sp. and any subsequent stuff as genus.
name_regex.append("^(" + anything + r"+)_(cf\.|sp\.|aff\.|nr\.|sect\.|subsect\.|subgen\.|ser\.|trib\.|str\.)(" + anything + "+)_" + ottid + "$")

# 16. with some non-basic-subspecies text: Genus_species_2VRR_BL#AH_ott1234
name_regex.append("^(" + normal_name + "+)_(" + normal_name + "+)_(" + anything + "+)_" + ottid + "$")

# 17. with some non-basic-species text: Genus_2VRR_BL#AH_ott1234
name_regex.append("^(" + normal_name + "+)_(" + anything + "+)_" + ottid + "$")

# 18. with some non-basic-Genus text: BL#AH_ott1234
name_regex.append("^(" + anything + "+)_" + ottid + "$")



hybrid = set([0, 1, 2])

standard_name = set([3,6,10,11,12,13,16,17])

single_name = set([4,5,7,9,14,18])

cf_name = set([15])

initial_cf_name = set([8])

def get_genus_and_species(name):
    """Take a node name for a species (or species subgroup or group) from the Open Tree of Life, and
    return a tuple with our best guess for the genus name and species name. If the name suggests this
    is a hybrid species, mark it for removal.
    """

    for i, regex in enumerate(name_regex):
        m = re.search(name_regex[i], name)
        if m:
            if i in hybrid:
                genus = "hybrid"
                species = "hybrid"
                break
            elif i in standard_name:
                genus = m.group(1)
                species = m.group(1) + " " + m.group(2)
                break
            elif i in single_name:
                genus =  m.group(1)
                species = m.group(1)
                break
            elif i in cf_name:
                genus =  m.group(1)
                species = m.group(1) + " " + m.group(2) + m.group(3)
                break
            elif i in initial_cf_name:
                genus =  m.group(2)
                species = m.group(2) + " " + m.group(3)
                break

    return (genus, species)
