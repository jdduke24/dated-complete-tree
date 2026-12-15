import os
os.chdir('/Users/Jonathan/Library/CloudStorage/Dropbox/Imperial/Tree_of_Life/Open_Tree/python/mee-clean/dated-complete-tree')

import sys
import numpy as np
from copy import copy
from copy import deepcopy

from dated_complete_tree import tree_loading
from dated_complete_tree import tree_labelling
from dated_complete_tree import tree_pruning
from dated_complete_tree import tree_topology
from dated_complete_tree import tree_dating
from dated_complete_tree import tree_metrics

import ete4


def label_pct_dates(parent):
    """Label each node with information about the dates in the tree below it."""

    if parent.is_leaf:
        results = [0,0,1]
    elif not parent.props["date"]:
        results = [1,0,0]
    else:
        results = [1,1,0]

    for child in parent.children:
        new_results = label_pct_dates(child)
        results[0] += new_results[0]
        results[1] += new_results[1]
        results[2] += new_results[2]

    parent.add_prop("child_tree_size", results[0])
    parent.add_prop("num_dates", results[1])
    parent.add_prop("num_leaves", results[2])

    parent.add_prop("imputed_date", False)

    return results


def delete_random_dates(tre, pct, rng):
    """Delete some dates at random from the tree. The pct parameter is a target proportion of dates to be removed -
    the actual proportion may be higher or lower."""

    count = 0
    for node in tre.traverse(strategy="preorder"):
        node.add_prop("orig_date", None)

        if node is tre:
            # if node is root of tree, ignore - we can't delete this date or the interp algos won't work
            continue

        if not node.is_leaf:
            # if node.date has a value and the value is > 0:
            if rng.random() < pct:
                node.props["orig_date"] = copy(node.props["date"])
                node.props["date"] = None
                count += 1

    print("crown date", tre.props["date"], " / dates deleted", count)


tree_files = [
    'ot_809_jetz_birds.tre',
    'ot_1990_upham_mammals.tre',
    'ot_2224_nitta_ferns.tre',
    'ot_2235_kawahara_butterflies.tre',
    'ot_2304_zuntini_angiosperms_young.tre',
    'ot_3055_stein_sharks.tre',
    'ot_3056_shen_fungi.tre',
    'ot_3275_portik_frogs.tre'
]

crown_ages = {}
tree_sizes = {}
for tree_file in tree_files:
    t = ete4.Tree('figures/figure9/molecular_trees/%s' % tree_file, parser=1)

    print(tree_file, "/", len(t), "species")

    tree_dating.compute_dates(t)

    crown_ages[tree_file] = t.props["date"]
    tree_sizes[tree_file] = len(t)


ls = [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1., 1.1, 1.2]

m = 0

date_pcts = [0.1, 0.25, 0.33, 0.5, 0.6, 0.7, 0.8, 0.9, 0.93, 0.96, 0.98, 0.99, 0.996, 1] # pct to throw away

repeats = 20

all_results = {}
crown_ages = {}
tree_sizes = {}

rng = np.random.default_rng(seed=100)
dating_rng = np.random.default_rng(seed=1000)


for date_pct in date_pcts:
    for tree_file in tree_files:
        t = ete4.Tree('figures/figure9/molecular_trees/%s' % tree_file, parser=1)

        print(tree_file, "/", len(t), "species")

        tree_dating.compute_dates(t)

        if tree_file not in all_results:
            all_results[tree_file] = {}
            crown_ages[tree_file] = t.props["date"]
            tree_sizes[tree_file] = len(t)

        dists = []
        for leaf in t.leaves():
            dists.append(leaf.dist)

        print("Pendant mean:", np.mean(dists))
        print("Pendant median:", np.median(dists))

        label_pct_dates(t)

        for rpt in range(repeats):
            pctdiffs_crown_all_edges = [[] for p in range(len(ls))]
            abs_pctdiffs_crown_all_edges = [[] for p in range(len(ls))]

            log_ratios_all_edges = [[] for p in range(len(ls))]
            abs_log_ratios_all_edges = [[] for p in range(len(ls))]

            pctdiffs_orig_all_edges = [[] for p in range(len(ls))]
            abs_pctdiffs_orig_all_edges = [[] for p in range(len(ls))]

            log_ratios_pendant_edges = [[] for p in range(len(ls))]
            abs_log_ratios_pendant_edges = [[] for p in range(len(ls))]

            lindiffs_all_edges = [[] for p in range(len(ls))]
            abs_lindiffs_all_edges = [[] for p in range(len(ls))]

            gammas = []

            t_copy = t.copy()

            delete_random_dates(t_copy, date_pct, rng)

            for i, l in enumerate(ls):
                print(l, m)
                stripped_tree = t_copy.copy()

                if 1.19 < l < 1.21:
                    tree_dating.impute_missing_dates(stripped_tree, use_birth_model=True, rng=dating_rng)
                elif 1.09 < l < 1.11:
                    tree_dating.impute_missing_dates(stripped_tree, use_logN_model=True)
                else:
                    tree_dating.impute_missing_dates(stripped_tree, l=l, m=m)

                tree_dating.compute_branch_lengths(stripped_tree)

                for node in stripped_tree.traverse(strategy="preorder"):
                    if node.props["orig_date"] is not None and node.props["imputed_date"] and node.props["imputation_type"] < 6:

                        orig_date_denom = max(node.props["orig_date"], 0.01)

                        pctdiffs_crown_all_edges[i].append((node.props["date"] - node.props["orig_date"]) / stripped_tree.props["date"])

                        abs_pctdiffs_crown_all_edges[i].append(np.abs(node.props["date"] - node.props["orig_date"]) / stripped_tree.props["date"])

                        log_ratios_all_edges[i].append(np.log(node.props["date"] / orig_date_denom))

                        abs_log_ratios_all_edges[i].append(np.abs( np.log( node.props["date"] / orig_date_denom)))

                        pctdiffs_orig_all_edges[i].append((node.props["date"] - node.props["orig_date"]) / orig_date_denom)

                        abs_pctdiffs_orig_all_edges[i].append(np.abs(node.props["date"] - node.props["orig_date"]) / orig_date_denom)

                        lindiffs_all_edges[i].append(node.props["date"] - node.props["orig_date"])

                        abs_lindiffs_all_edges[i].append(np.abs(node.props["date"] - node.props["orig_date"]))

                for leaf in stripped_tree.leaves():
                    node = leaf.up

                    if node.props["orig_date"] is not None and node.props["imputed_date"] and node.props["imputation_type"] < 6:
                        orig_date_denom = max(node.props["orig_date"], 0.01)

                        log_ratios_pendant_edges[i].append(np.log(node.props["date"] / orig_date_denom))

                        abs_log_ratios_pendant_edges[i].append(np.abs( np.log( node.props["date"] / orig_date_denom)))

                gammas.append(tree_metrics.compute_gamma(stripped_tree))

            for i, l in enumerate(ls):
                print(len(abs_pctdiffs_crown_all_edges[i]), len(log_ratios_pendant_edges[i]))

                all_results[tree_file][(date_pct, l, m, rpt)] = (t_copy.props["num_leaves"],        # 0
                                                                 t_copy.props["child_tree_size"],   # 1
                                                                 t_copy.props["num_dates"],         # 2
                                                                 len(abs_pctdiffs_crown_all_edges[i]), # 3
                                                                 len(log_ratios_pendant_edges[i]),     # 4

                                                                 np.median(pctdiffs_crown_all_edges[i]),           # 5
                                                                 np.median(abs_pctdiffs_crown_all_edges[i]),       # 6

                                                                 np.median(log_ratios_all_edges[i]),     # 7
                                                                 np.median(abs_log_ratios_all_edges[i]), # 8

                                                                 np.median(pctdiffs_orig_all_edges[i]),     # 9
                                                                 np.median(abs_pctdiffs_orig_all_edges[i]), # 10

                                                                 np.median(log_ratios_pendant_edges[i]), # 11
                                                                 np.median(abs_log_ratios_pendant_edges[i]),   # 12

                                                                 np.median(lindiffs_all_edges[i]), # 13
                                                                 np.median(abs_lindiffs_all_edges[i]),   # 14

                                                                 gammas[i])              # 15


import pickle
with open('figures/figure3/all_figure3_results.pickle', 'wb') as f:
    pickle.dump(all_results, f, pickle.HIGHEST_PROTOCOL)
