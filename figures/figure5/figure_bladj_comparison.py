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


import os
os.chdir('/Users/Jonathan/Library/CloudStorage/Dropbox/Imperial/Tree_of_Life/Open_Tree/python/mee-clean/dated-complete-tree')

import matplotlib.pyplot as plt
import numpy as np

from scipy import stats

def loglog_fit(x, y, conf=0.95):
    """OLS fit of log(y) = a + b*log(x). Returns slope, its standard error, and a CI."""
    r = stats.linregress(np.log(x), np.log(y))
    t = stats.t.ppf(0.5 + conf / 2, df=len(x) - 2)
    return r.slope, r.intercept, r.stderr, (r.slope - t * r.stderr, r.slope + t * r.stderr)

def compare_slopes(x1, y1, x2, y2, conf=0.95):
    """Welch-style test of slope1 - slope2 for two independent datasets.
    Returns difference, its SE, CI, and two-sided p-value."""
    b1, se1, _ = loglog_fit(x1, y1)
    b2, se2, _ = loglog_fit(x2, y2)
    diff, se = b1 - b2, np.hypot(se1, se2)
    df = se**4 / (se1**4 / (len(x1) - 2) + se2**4 / (len(x2) - 2))
    p = 2 * stats.t.sf(abs(diff / se), df)
    tc = stats.t.ppf(0.5 + conf / 2, df)
    return diff, se, (diff - tc * se, diff + tc * se), p

def bootstrap_ratio(x1, y1, x2, y2, n_boot=10000, conf=0.95, seed=0):
    """Percentile bootstrap CI for slope1/slope2 (resamples points within each dataset)."""
    rng = np.random.default_rng(seed)
    lx1, ly1, lx2, ly2 = map(np.log, (x1, y1, x2, y2))
    ratios = []
    for _ in range(n_boot):
        i = rng.integers(0, len(lx1), len(lx1))
        j = rng.integers(0, len(lx2), len(lx2))
        if len(set(i)) < 3 or len(set(j)) < 3:   # need distinct x values to fit a line
            continue
        ratios.append(stats.linregress(lx1[i], ly1[i]).slope /
                      stats.linregress(lx2[j], ly2[j]).slope)
    return np.percentile(ratios, [50 * (1 - conf), 50 * (1 + conf)])


# read in comparison times (see benchmarking.py) from a csv and make the figure from them

# fin = open("figures/figure7/bladj vs me.csv", 'r')

import pickle
with open('figures/figure7/benchmarking_results_20.pickle', 'rb') as f:
    tree_sizes, python_times, phylocom_times, eqsls_times, lnn_times, birth_times = pickle.load(f)

# import pickle
# with open('figures/figure7/benchmarking_python_only.pickle', 'rb') as f:
#     python_times = pickle.load(f)

import pickle
with open('figures/figure7/benchmarking_results_20-faster.pickle', 'rb') as f:
    tree_sizes, python_times, eqsls_times, lnn_times, birth_times = pickle.load(f)


spp = []
bladj = []
bladj_iqr = []
me = []
me_iqr = []
for tree in tree_sizes:
    print(tree)
    spp.append(tree_sizes[tree])

    med = 1/60*np.median(python_times[tree])
    me.append(med)
    me_iqr.append(med - (1/60*np.percentile(python_times[tree], 25), 1/60*np.percentile(python_times[tree], 75) - med))

    if tree in phylocom_times and len(phylocom_times[tree]) > 0:
        med = 1/60*np.median(phylocom_times[tree])
        bladj.append(med)
        bladj_iqr.append(med - (1/60*np.percentile(phylocom_times[tree], 25), 1/60*np.percentile(phylocom_times[tree], 75) - med))


fig = plt.figure(figsize=(5.2,4.5))
ax1 = fig.add_subplot(111)

slope_bladj, intercept_bladj, stderr_bladj, ci_bladj = loglog_fit(spp[:-3], bladj)
slope_me, intercept_me, stderr_me, ci_me = loglog_fit(spp, me)

a = ax1.errorbar(spp[:-3], bladj, yerr=np.transpose(bladj_iqr), fmt='o', label="Phylocom EQS-L implementation (bladj)", color="C0", zorder=1)

xs = np.array([spp[0], spp[-1]])
b, = ax1.plot(xs, np.exp(intercept_bladj) * xs**slope_bladj, ':', label="Fitted slope = %.2f (95%% CI: %.2f-%.2f)" % (slope_bladj, ci_bladj[0], ci_bladj[1]), color="C0", zorder=2)

xs = np.array(spp[-3:])
c = ax1.scatter(xs, np.exp(intercept_bladj) * xs**slope_bladj, marker='o', facecolors="none", edgecolors="C0", label="Phylocom projected run times", zorder=3)
projections = np.exp(intercept_bladj) * xs**slope_bladj
projections_days = projections / 60 / 24

d = ax1.errorbar(spp, me, yerr=np.transpose(me_iqr), fmt="^", label="Our EQS-L implementation", color="C1", zorder=4)

xs = np.array([spp[0], spp[-1]])
e, = ax1.plot(xs, np.exp(intercept_me) * xs**slope_me, '--', label="Fitted slope = %.2f (95%% CI: %.2f-%.2f)" % (slope_me, ci_me[0], ci_me[1]), lw=1.2, color="C1", zorder=5)

ax1.set_xscale("log")
ax1.set_yscale("log")

ax1.set_xticklabels(labels=ax1.get_xticklabels(), fontfamily="Arial", fontsize="small")
ax1.set_yticklabels(labels=ax1.get_yticklabels(), fontfamily="Arial", fontsize="small")

ax1.set_xlabel("Number of nodes (log scale)", fontfamily="Arial", fontsize="small")
ax1.set_ylabel("Run time (minutes, log scale)", fontfamily="Arial", fontsize="small")

ax1.legend(handles=[a,b,c,d,e], loc="upper left", frameon=False, prop={"family":"Arial", "size":"small"})

ax1.text(spp[-1]*1.2 ,projections[-1], "%.0f days" % projections_days[-1], color="black", verticalalignment="center", size="x-small", fontfamily="Arial")
ax1.text(spp[-1]*1.2, me[-1]*0.98,"%.0f seconds" % (me[-1]*60), color="black", verticalalignment="center", size="x-small", fontfamily="Arial")


xmin, xmax = ax1.get_xlim()
ax1.set_xlim(xmin, xmax*4)

ymin, ymax = ax1.get_ylim()

ax1.plot([spp[-1], spp[-1]], [ymin, ymin*10], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-1]*1.06,1.3e-4,"Complete\ntree", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.plot([spp[-3], spp[-3]], [ymin, ymin*10], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-3]*1.06,1.3e-4,"Flowering\nplants", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.plot([spp[-4], spp[-4]], [ymin, ymin*10], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-4]*1.06,1.3e-4,"Gastropods", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.plot([spp[-7], spp[-7]], [ymin, ymin*10], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-7]*1.06,1.3e-4,"Squamates", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.set_ylim(ymin, ymax)

ax1.yaxis.get_minor_locator().set_params(numticks=100)


fig.tight_layout()
fig.savefig("figures/figure7/bladj_v_me_fitted--.pdf")

plt.close()


#######################################################################

spp = []
eqsl = []
eqsl_iqr = []
eqsls = []
eqsls_iqr = []
lnn = []
lnn_iqr = []
birth = []
birth_iqr = []
for tree in tree_sizes:
    print(tree)
    spp.append(tree_sizes[tree])

    med = 1/60*np.median(python_times[tree])
    eqsl.append(med)
    eqsl_iqr.append(med - (1/60*np.percentile(python_times[tree], 25), 1/60*np.percentile(python_times[tree], 75) - med))

    med = 1/60*np.median(eqsls_times[tree])
    eqsls.append(med)
    eqsls_iqr.append(med - (1/60*np.percentile(eqsls_times[tree], 25), 1/60*np.percentile(eqsls_times[tree], 75) - med))

    med = 1/60*np.median(lnn_times[tree])
    lnn.append(med)
    lnn_iqr.append(med - (1/60*np.percentile(lnn_times[tree], 25), 1/60*np.percentile(lnn_times[tree], 75) - med))

    med = 1/60*np.median(birth_times[tree])
    birth.append(med)
    birth_iqr.append(med - (1/60*np.percentile(birth_times[tree], 25), 1/60*np.percentile(birth_times[tree], 75) - med))

fig = plt.figure(figsize=(5.2,4.5))
ax1 = fig.add_subplot(111)

slope_eqsl, intercept_eqsl, stderr_eqsl, ci_eqsl = loglog_fit(spp, eqsl)
slope_eqsls, intercept_eqsls, stderr_eqsls, ci_eqsls = loglog_fit(spp, eqsls)
slope_lnn, intercept_lnn, stderr_lnn, ci_lnn = loglog_fit(spp, lnn)
slope_birth, intercept_birth, stderr_birth, ci_birth = loglog_fit(spp, birth)

a = ax1.errorbar(spp, eqsl, yerr=np.transpose(eqsl_iqr), fmt="^", label="EQS-L", color="C1", zorder=4, ms=4)
b = ax1.errorbar(spp, eqsls, yerr=np.transpose(eqsls_iqr), fmt="o", label="EQS-LS", color="C4", zorder=4, ms=4)
c = ax1.errorbar(spp, lnn, yerr=np.transpose(lnn_iqr), fmt="v", label="LnN", color="C2", zorder=4, ms=4)
d = ax1.errorbar(spp, birth, yerr=np.transpose(birth_iqr), fmt="s", label="BM", color="C3", zorder=4, ms=4)

xs = np.array([spp[0], spp[-1]])

e, = ax1.plot(xs, np.exp(intercept_eqsl) * xs**slope_eqsl, '--', label="Fitted slope = %.2f (95%% CI: %.2f-%.2f)" % (slope_eqsl, ci_eqsl[0], ci_eqsl[1]), lw=1.1, color="C1", zorder=5)

f, = ax1.plot(xs, np.exp(intercept_eqsls) * xs**slope_eqsls, '--', label="Fitted slope = %.2f (95%% CI: %.2f-%.2f)" % (slope_eqsls, ci_eqsls[0], ci_eqsls[1]), lw=1.1, color="C2", zorder=5)

g, = ax1.plot(xs, np.exp(intercept_lnn) * xs**slope_lnn, '--', label="Fitted slope = %.2f (95%% CI: %.2f-%.2f)" % (slope_lnn, ci_lnn[0], ci_lnn[1]), lw=1.1, color="C3", zorder=5)

h, = ax1.plot(xs, np.exp(intercept_birth) * xs**slope_birth, '--', label="Fitted slope = %.2f (95%% CI: %.2f-%.2f)" % (slope_birth, ci_birth[0], ci_birth[1]), lw=1.1, color="C4", zorder=5)

ax1.set_xscale("log")
ax1.set_yscale("log")

ax1.set_xticklabels(labels=ax1.get_xticklabels(), fontfamily="Arial", fontsize="small")
ax1.set_yticklabels(labels=ax1.get_yticklabels(), fontfamily="Arial", fontsize="small")

ax1.set_xlabel("Number of nodes (log scale)", fontfamily="Arial", fontsize="small")
ax1.set_ylabel("Run time (minutes, log scale)", fontfamily="Arial", fontsize="small")

ax1.legend(handles=[a,e,b,f,c,g,d,h], loc="upper left", frameon=False, prop={"family":"Arial", "size":"small"})

ax1.text(spp[-1]*1.2, eqsls[-1]*0.85,"%.0f seconds" % (eqsls[-1]*60), color="C4", verticalalignment="bottom", size="x-small", fontfamily="Arial")
ax1.text(spp[-1]*1.2, lnn[-1],"%.0f seconds" % (lnn[-1]*60), color="C2", verticalalignment="top", size="x-small", fontfamily="Arial")
ax1.text(spp[-1]*1.2, birth[-1],"%.0f seconds" % (birth[-1]*60), color="C3", verticalalignment="center", size="x-small", fontfamily="Arial")


xmin, xmax = ax1.get_xlim()
ax1.set_xlim(xmin, xmax*4)

ymin, ymax = ax1.get_ylim()

ax1.plot([spp[-1], spp[-1]], [ymin, ymin*5], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-1]*1.06,1e-4,"Complete\ntree", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.plot([spp[-3], spp[-3]], [ymin, ymin*5], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-3]*1.06,1e-4,"Flowering\nplants", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.plot([spp[-4], spp[-4]], [ymin, ymin*5], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-4]*1.06,1e-4,"Gastropods", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.plot([spp[-7], spp[-7]], [ymin, ymin*5], lw=0.5, color="#888888", zorder=-200)
ax1.text(spp[-7]*1.06,1e-4,"Squamates", color="#888888", verticalalignment="top", size="x-small", fontfamily="Arial")

ax1.set_ylim(ymin, ymax)

ax1.yaxis.get_minor_locator().set_params(numticks=100)


fig.tight_layout()
fig.savefig("figures/figure7/all_algos--.pdf")

plt.close()
