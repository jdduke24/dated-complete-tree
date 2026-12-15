import os
os.chdir('/Users/Jonathan/Library/CloudStorage/Dropbox/Imperial/Tree_of_Life/Open_Tree/python/mee-clean/dated-complete-tree')

import numpy as np
import matplotlib.pyplot as plt
from copy import copy
from copy import deepcopy

from dated_complete_tree import tree_dating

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


def get_oos_mean_std(parameter_results, metric, min_l=0.01, max_l=0.99):
    """Get out of sample performance using leave-one-out cross-validation"""

    oos_results = []

    for n in range(len(parameter_results[metric][0.5])):
        # for each of the 8 trees in turn

        # make a copy of the results
        ins_results = deepcopy(parameter_results)

        # go through each lambda and delete the results for the tree number n
        ls_to_delete = []
        for l in ins_results[metric]:
            if l < min_l or l > max_l:
                # ignore EQS-S, EQS-L, LnN, BM
                ls_to_delete.append(l)
                continue

            del ins_results[metric][l][n]

        for l in ls_to_delete:
            del ins_results[metric][l]

        # print(choose_optimum(ins_results, metric, 0))
        optimum_l, mn, std = choose_optimum(ins_results, metric, 0, min_l=min_l, max_l=max_l)

        # print(parameter_results[metric][optimum_l][n])

        oos_results.append(parameter_results[metric][optimum_l][n])

    ins_optimum_l, mn, std = choose_optimum(parameter_results, metric, 0, ignore_non_eqsls=True, min_l=min_l, max_l=max_l)

    return ins_optimum_l, mn, std, np.mean(oos_results), np.std(oos_results)


def choose_optimum(parameter_results, metric, target, absolute=True, ignore_non_eqsls=False, min_l=0.01, max_l=0.99):
    """Given a set of EQS-LS results for multiple parameter settings, return the value of the parameter that
    gives the optimal result."""

    options = []
    for i, key in enumerate(parameter_results[metric]):
        if ignore_non_eqsls and (key < min_l or key > max_l):
            continue

        if absolute:
            options.append((np.abs(np.mean(parameter_results[metric][key]) - target), key, np.std(parameter_results[metric][key])))
        else:
            options.append((np.mean(parameter_results[metric][key]) - target, key, np.std(parameter_results[metric][key])))

    min_option = min(options)

    return min_option[1], min_option[0], min_option[2]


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
    t = ete4.Tree('figures/figure6/molecular_trees/%s' % tree_file, parser=1)

    print(tree_file, "/", len(t), "species")

    tree_dating.compute_dates(t)

    crown_ages[tree_file] = t.props["date"]
    tree_sizes[tree_file] = len(t)


ls = [0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.85, 0.9, 0.95, 1., 1.1, 1.2]

import pickle
with open('figures/figure6/all_figure3_results.pickle', 'rb') as f:
    all_results = pickle.load(f)

#######
# row per date_pct

date_pcts = [0.99, 0.96, 0.9, 0.7, 0.5]

titles = {
    'abs_pctdiffs_crown_all_edges': ('Absolute error relative to crown age', 'Absolute error as percentage of crown age'),
    'pctdiffs_crown_all_edges': ('Error relative to crown age', 'Error as percentage of crown age'),

    # 'lindiffs_all_edges': ('Difference in age', 'Difference (Myr)'),

    # 'abs_lindiffs_all_edges': ('Absolute difference in age', 'Absolute difference (Myr)'),

    # 'abs_log_ratios_all_edges': ('Absolute log ratio', 'abs(log(interpolated date / original date))'),
    # 'log_ratios_all_edges': ('Log ratio', 'log(interpolated date / original date)'),
    # 'abs_pctdiffs_orig_all_edges': ('Absolute error relative to original age', 'Absolute error as percentage of original age'),
    # 'pctdiffs_orig_all_edges': ('Error relative to original age', 'Error as percentage of original age'),

    # 'abs_log_ratios_pendant_edges': ('Absolute difference: pendants', 'Absolute difference (Myr)'),
    # 'log_ratios_pendant_edges': ('Difference in age: pendants', 'Difference (Myr)'),
}

x_values = {0.:  (0.1, 'C0', 'EQS-S', 'D'),
            1.:  (0.15, 'C1', 'EQS-L', '^'),
            1.1: (0.2, 'C2', 'LnN', 'v'),
            1.2: (0.25, 'C3', 'BM', 's')}

metric_choice = 'pctdiffs_crown_all_edges'

fig = plt.figure(figsize=(10,12))

gs = fig.add_gridspec(15,5)

ylims = [[]]*len(titles)

for d, date_pct in enumerate(date_pcts):
    parameter_results = {
        'pctdiffs_crown_all_edges': {},
        'abs_pctdiffs_crown_all_edges': {},
        'log_ratios_all_edges': {},
        'abs_log_ratios_all_edges': {},
        'pctdiffs_orig_all_edges': {},
        'abs_pctdiffs_orig_all_edges': {},
        'lindiffs_all_edges': {},
        'abs_lindiffs_all_edges': {},
        'log_ratios_pendant_edges': {},
        'abs_log_ratios_pendant_edges': {}
    }

    for l in ls:
        for tree_file in all_results:
            pctdiffs_crown_all_edges_means = []
            abs_pctdiffs_crown_all_edges_means = []

            log_ratios_all_edges_means = []
            abs_log_ratios_all_edges_means = []

            pctdiffs_orig_all_edges_means = []
            abs_pctdiffs_orig_all_edges_means = []

            log_ratios_pendant_edges_means = []
            abs_log_ratios_pendant_edges_means = []

            lindiffs_all_edges_means = []
            abs_lindiffs_all_edges_means = []

            for key in all_results[tree_file]:
                if key[0] == date_pct and key[1] == l:
                    # print(date_pct, l)
                    pctdiffs_crown_all_edges_means.append(all_results[tree_file][key][5])
                    abs_pctdiffs_crown_all_edges_means.append(all_results[tree_file][key][6])

                    log_ratios_all_edges_means.append(all_results[tree_file][key][7])
                    abs_log_ratios_all_edges_means.append(all_results[tree_file][key][8])

                    pctdiffs_orig_all_edges_means.append(all_results[tree_file][key][9])
                    abs_pctdiffs_orig_all_edges_means.append(all_results[tree_file][key][10])

                    log_ratios_pendant_edges_means.append(all_results[tree_file][key][11])
                    abs_log_ratios_pendant_edges_means.append(all_results[tree_file][key][12])

                    lindiffs_all_edges_means.append(all_results[tree_file][key][13])
                    abs_lindiffs_all_edges_means.append(all_results[tree_file][key][14])

            if l not in parameter_results['abs_pctdiffs_crown_all_edges']:
                parameter_results['pctdiffs_crown_all_edges'][l] = []
                parameter_results['abs_pctdiffs_crown_all_edges'][l] = []

                parameter_results['log_ratios_all_edges'][l] = []
                parameter_results['abs_log_ratios_all_edges'][l] = []

                parameter_results['pctdiffs_orig_all_edges'][l] = []
                parameter_results['abs_pctdiffs_orig_all_edges'][l] = []

                parameter_results['log_ratios_pendant_edges'][l] = []
                parameter_results['abs_log_ratios_pendant_edges'][l] = []

                parameter_results['lindiffs_all_edges'][l] = []
                parameter_results['abs_lindiffs_all_edges'][l] = []

            parameter_results['pctdiffs_crown_all_edges'][l].append(np.mean(pctdiffs_crown_all_edges_means))

            parameter_results['abs_pctdiffs_crown_all_edges'][l].append(np.mean(abs_pctdiffs_crown_all_edges_means))

            parameter_results['log_ratios_all_edges'][l].append(np.mean(log_ratios_all_edges_means))

            parameter_results['abs_log_ratios_all_edges'][l].append(np.mean(abs_log_ratios_all_edges_means))

            parameter_results['pctdiffs_orig_all_edges'][l].append(np.mean(pctdiffs_orig_all_edges_means))

            parameter_results['abs_pctdiffs_orig_all_edges'][l].append(np.mean(abs_pctdiffs_orig_all_edges_means))

            parameter_results['log_ratios_pendant_edges'][l].append(np.mean(log_ratios_pendant_edges_means))

            parameter_results['abs_log_ratios_pendant_edges'][l].append(np.mean(abs_log_ratios_pendant_edges_means))

            parameter_results['lindiffs_all_edges'][l].append(np.mean(lindiffs_all_edges_means))

            parameter_results['abs_lindiffs_all_edges'][l].append(np.mean(abs_lindiffs_all_edges_means))


    # draw row of plots for the metric we are using to select the optimal lambda
    for i, metric in enumerate(titles):
        # if metric != metric_choice:
        #     continue

        print(date_pct, metric)
        print(len(titles), len(date_pcts), d*len(titles) + i + 1)
        # ax = fig.add_subplot(len(titles)+1, len(date_pcts), i*len(date_pcts) + d + 1)
        ax = fig.add_subplot(gs[i*5:i*5+5, d])

        done_eqs_ls = False
        for l in parameter_results[metric]:
            if l in x_values:
                ax.errorbar(x_values[l][0], np.mean(parameter_results[metric][l]), yerr=np.std(parameter_results[metric][l]), marker=x_values[l][3], markersize=8, color=x_values[l][1], label=x_values[l][2])
            else:
                if done_eqs_ls:
                    continue

                ins_optimum_l, ins_mn, ins_std, oos_mn, oos_std = get_oos_mean_std(parameter_results, metric, min_l=0, max_l=1)
                ax.errorbar(0.3, oos_mn, yerr=oos_std, marker='o', markersize=8, color="C4", label='EQS-LS')
                ax.text(0.318, oos_mn, rf"$ \boldsymbol{{ \alpha={ins_optimum_l:.2f} }}$", color="C4", fontsize="small", fontfamily="Arial", verticalalignment="top", horizontalalignment="left")

                done_eqs_ls = True


        ax.axhline(0, color="lightgrey", linestyle="--", zorder=-100)

        ax.set_xticks([])
        ax.set_xticklabels([])
        ax.set_xlim(0.05, 0.5)

        if i == 0:
            if (date_pct*1000)%10 == 0:
                ax.set_title(f"{round(date_pct*100)}% of dates missing", fontsize="medium", fontfamily="Arial")
            else:
                ax.set_title(f"{date_pct*100:.1f}% of dates missing", fontsize="medium", fontfamily="Arial")

        if d == 0:
            if "abs" in metric:
                ax.set_ylim(0, ax.get_ylim()[1])
                ax.set_ylim(0, 0.08)
            else:
                ax.set_ylim(-0.078, 0.078)

            ylims[i] = ax.get_ylim()
            ax.set_ylabel(titles[metric][1], fontfamily="Arial")
        else:
            ax.set_ylim(ylims[i])

        if "pct" in metric:
            if "abs" in metric:
                yticks = np.arange(0, 0.081, 0.01)
                yticklabels = [f"{round(tick*100)}%" for tick in yticks]
            else:
                yticks = np.arange(-0.06, 0.061, 0.02)
                yticklabels = [f"{round(tick*100)}%" for tick in yticks]
            ax.set_yticks(yticks)
            ax.set_yticklabels(yticklabels, fontfamily="Arial")

        if d > 0:
            ax.set_yticklabels([])

        if i == 0 and d == len(date_pcts)-1:
            handles, labels = ax.get_legend_handles_labels()
            order = [0, 2, 3, 4, 1]

            ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper right", prop={"family":"Arial", "size":"medium"}, frameon=False)


import csv

x = []
y = []

with open('figures/figure6/interp_alpha_results.csv', 'r') as csvfile:
    rdr = csv.reader(csvfile)
    for idx, line in enumerate(rdr):
        x.append(-float(line[0]))
        y.append(float(line[1]))



ax = fig.add_subplot(gs[11:15, 1:4])

ax.plot(x,y, color="C4", linewidth=2, label="$\\alpha$ parameter to be used in EQS-LS")
# ax.set_title("", fontsize="medium", fontfamily="Arial")
ax.legend(prop={"family":"Arial", "size":"medium"}, frameon=False, loc="lower right")

ax.set_xlim(-100,0)
ax.set_ylim(0,1.1)

xticks = ax.get_xticks()
ax.set_xticks(xticks)
xticklabels = []
for tick in xticks:
    xticklabels.append(str(100-int(tick+100)) + "%")
ax.set_xticklabels(xticklabels, fontfamily="Arial")

ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8, 1])
ax.set_yticklabels([label for label in ax.get_yticklabels()], fontsize="medium", fontfamily="Arial")

ax.set_xlabel("Proportion of dates missing", fontsize="medium", fontfamily="Arial")
ax.set_ylabel("$\\alpha$ parameter", fontsize="medium", fontfamily="Arial")

fig.text(0.077, 0.9, "A", fontfamily="Arial", fontsize="large", fontweight="bold")
fig.text(0.236, 0.315, "B", fontfamily="Arial", fontsize="large", fontweight="bold")

# fig.tight_layout()
fig.savefig("figures/figure6/all_results_50_to_99.png", dpi=300)

plt.close()




#######
# row per date_pct

date_pcts = [1, 0.99, 0.96, 0.93, 0.9, 0.7, 0.5, 0.33, 0.25, 0.1]

titles = {
    'abs_pctdiffs_crown_all_edges': ('Absolute error relative to crown age', 'Absolute error as percentage of crown age'),
    'pctdiffs_crown_all_edges': ('Error relative to crown age', 'Error as percentage of crown age'),

    # 'lindiffs_all_edges': ('Difference in age', 'Difference (Myr)'),

    # 'abs_lindiffs_all_edges': ('Absolute difference in age', 'Absolute difference (Myr)'),

    # 'abs_log_ratios_all_edges': ('Absolute log ratio', 'abs(log(interpolated date / original date))'),
    # 'log_ratios_all_edges': ('Log ratio', 'log(interpolated date / original date)'),
    # 'abs_pctdiffs_orig_all_edges': ('Absolute error relative to original age', 'Absolute error as percentage of original age'),
    # 'pctdiffs_orig_all_edges': ('Error relative to original age', 'Error as percentage of original age'),

    # 'abs_log_ratios_pendant_edges': ('Absolute difference: pendants', 'Absolute difference (Myr)'),
    # 'log_ratios_pendant_edges': ('Difference in age: pendants', 'Difference (Myr)'),
}

x_values = {0.:  (0.1, 'C0', 'EQS-S', 'D'),
            1.:  (0.15, 'C1', 'EQS-L', '^'),
            1.1: (0.2, 'C2', 'LnN', 'v'),
            1.2: (0.25, 'C3', 'BM', 's')}

metric_choice = 'pctdiffs_crown_all_edges'

fig = plt.figure(figsize=(18,8))

n = len(date_pcts)
gs = fig.add_gridspec(2,n)

ylims = [[]]*len(titles)

for d, date_pct in enumerate(date_pcts):
    parameter_results = {
        'pctdiffs_crown_all_edges': {},
        'abs_pctdiffs_crown_all_edges': {},
        'log_ratios_all_edges': {},
        'abs_log_ratios_all_edges': {},
        'pctdiffs_orig_all_edges': {},
        'abs_pctdiffs_orig_all_edges': {},
        'lindiffs_all_edges': {},
        'abs_lindiffs_all_edges': {},
        'log_ratios_pendant_edges': {},
        'abs_log_ratios_pendant_edges': {}
    }

    for l in ls:
        for tree_file in all_results:
            pctdiffs_crown_all_edges_means = []
            abs_pctdiffs_crown_all_edges_means = []

            log_ratios_all_edges_means = []
            abs_log_ratios_all_edges_means = []

            pctdiffs_orig_all_edges_means = []
            abs_pctdiffs_orig_all_edges_means = []

            log_ratios_pendant_edges_means = []
            abs_log_ratios_pendant_edges_means = []

            lindiffs_all_edges_means = []
            abs_lindiffs_all_edges_means = []

            for key in all_results[tree_file]:
                if key[0] == date_pct and key[1] == l:
                    # print(date_pct, l)
                    pctdiffs_crown_all_edges_means.append(all_results[tree_file][key][5])
                    abs_pctdiffs_crown_all_edges_means.append(all_results[tree_file][key][6])

                    log_ratios_all_edges_means.append(all_results[tree_file][key][7])
                    abs_log_ratios_all_edges_means.append(all_results[tree_file][key][8])

                    pctdiffs_orig_all_edges_means.append(all_results[tree_file][key][9])
                    abs_pctdiffs_orig_all_edges_means.append(all_results[tree_file][key][10])

                    log_ratios_pendant_edges_means.append(all_results[tree_file][key][11])
                    abs_log_ratios_pendant_edges_means.append(all_results[tree_file][key][12])

                    lindiffs_all_edges_means.append(all_results[tree_file][key][13])
                    abs_lindiffs_all_edges_means.append(all_results[tree_file][key][14])

            if l not in parameter_results['abs_pctdiffs_crown_all_edges']:
                parameter_results['pctdiffs_crown_all_edges'][l] = []
                parameter_results['abs_pctdiffs_crown_all_edges'][l] = []

                parameter_results['log_ratios_all_edges'][l] = []
                parameter_results['abs_log_ratios_all_edges'][l] = []

                parameter_results['pctdiffs_orig_all_edges'][l] = []
                parameter_results['abs_pctdiffs_orig_all_edges'][l] = []

                parameter_results['log_ratios_pendant_edges'][l] = []
                parameter_results['abs_log_ratios_pendant_edges'][l] = []

                parameter_results['lindiffs_all_edges'][l] = []
                parameter_results['abs_lindiffs_all_edges'][l] = []

            parameter_results['pctdiffs_crown_all_edges'][l].append(np.mean(pctdiffs_crown_all_edges_means))

            parameter_results['abs_pctdiffs_crown_all_edges'][l].append(np.mean(abs_pctdiffs_crown_all_edges_means))

            parameter_results['log_ratios_all_edges'][l].append(np.mean(log_ratios_all_edges_means))

            parameter_results['abs_log_ratios_all_edges'][l].append(np.mean(abs_log_ratios_all_edges_means))

            parameter_results['pctdiffs_orig_all_edges'][l].append(np.mean(pctdiffs_orig_all_edges_means))

            parameter_results['abs_pctdiffs_orig_all_edges'][l].append(np.mean(abs_pctdiffs_orig_all_edges_means))

            parameter_results['log_ratios_pendant_edges'][l].append(np.mean(log_ratios_pendant_edges_means))

            parameter_results['abs_log_ratios_pendant_edges'][l].append(np.mean(abs_log_ratios_pendant_edges_means))

            parameter_results['lindiffs_all_edges'][l].append(np.mean(lindiffs_all_edges_means))

            parameter_results['abs_lindiffs_all_edges'][l].append(np.mean(abs_lindiffs_all_edges_means))


    # draw row of plots for the metric we are using to select the optimal lambda
    for i, metric in enumerate(titles):
        # if metric != metric_choice:
        #     continue

        print(date_pct, metric)
        print(len(titles), len(date_pcts), d*len(titles) + i + 1)
        # ax = fig.add_subplot(len(titles)+1, len(date_pcts), i*len(date_pcts) + d + 1)

        ax = fig.add_subplot(gs[i % 2, d])

        done_eqs_ls = False
        for l in parameter_results[metric]:
            if l in x_values:
                ax.errorbar(x_values[l][0], np.mean(parameter_results[metric][l]), yerr=np.std(parameter_results[metric][l]), marker=x_values[l][3], markersize=8, color=x_values[l][1], label=x_values[l][2])
            else:
                if done_eqs_ls:
                    continue

                ins_optimum_l, ins_mn, ins_std, oos_mn, oos_std = get_oos_mean_std(parameter_results, metric, min_l=0, max_l=1)
                ax.errorbar(0.3, oos_mn, yerr=oos_std, marker='o', markersize=8, color="C4", label='EQS-LS')
                ax.text(0.318, oos_mn, rf"$ \boldsymbol{{ \alpha={ins_optimum_l:.2f} }}$", color="C4", fontsize="small", fontfamily="Arial", verticalalignment="top", horizontalalignment="left")

                done_eqs_ls = True


        ax.axhline(0, color="lightgrey", linestyle="--", zorder=-100)

        ax.set_xticks([])
        ax.set_xticklabels([])
        ax.set_xlim(0.05, 0.5)

        if i == 0:
            if (date_pct*1000)%10 == 0:
                ax.set_title(f"{round(date_pct*100)}% of dates missing", fontsize="medium", fontfamily="Arial")
            else:
                ax.set_title(f"{date_pct*100:.1f}% of dates missing", fontsize="medium", fontfamily="Arial")

        top_lims_min = 0
        top_lims_max = 0.181
        bot_lims_min = -0.2
        bot_lims_max = 0.21

        if d == 0:
            if "abs" in metric:
                ax.set_ylim(top_lims_min, top_lims_max)
            else:
                ax.set_ylim(bot_lims_min, bot_lims_max)

            ylims[i] = ax.get_ylim()
            ax.set_ylabel(titles[metric][1], fontfamily="Arial")
        else:
            ax.set_ylim(ylims[i])

        if "pct" in metric:
            if "abs" in metric:
                yticks = np.arange(top_lims_min, top_lims_max, 0.02)
                yticklabels = [f"{round(tick*100)}%" for tick in yticks]
            else:
                yticks = np.arange(bot_lims_min, bot_lims_max, 0.04)
                yticklabels = [f"{round(tick*100)}%" for tick in yticks]
            ax.set_yticks(yticks)
            ax.set_yticklabels(yticklabels, fontfamily="Arial")

        if d > 0:
            ax.set_yticklabels([])

        if i == 0 and d == len(date_pcts)-1:
            handles, labels = ax.get_legend_handles_labels()
            order = [0, 2, 3, 4, 1]

            ax.legend([handles[i] for i in order], [labels[i] for i in order], loc="upper right", prop={"family":"Arial", "size":"medium"}, frameon=False)

fig.tight_layout()
fig.savefig("figures/figure6/all_results_10_to_100.png", dpi=300)
