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

os.chdir('/Users/Jonathan/Library/CloudStorage/Dropbox/Imperial/Tree_of_Life/Open_Tree/python/mee-clean/dated-complete-tree/figures/figure7')

import sys
import contextlib
import shutil
import subprocess
import time

import gc
import numpy as np

from dated_complete_tree import tree_dating


rng = np.random.default_rng(1)

input_trees = [
    'Columbiformes_ott363030',
    'Muridae_ott816256',
    'mrcaott1822ott688506',
    'Jungermanniales_ott56621',
    'Squamata_ott35888',
    'Stramenopiles_ott266745',
    'Teleostei_ott212201',
    'Gastropoda_ott409995',
    'Magnoliopsida_ott99252',
    'Metazoa_ott691846',
    'cellular_organisms_ott93302'
]

tree_sizes = {}
import ete4
for tree in input_trees:
    print(tree)
    t = ete4.Tree(open(f"phylocom_tests/{tree}.phylo").read(), parser=1)
    tree_sizes[tree] = sum(1 for _ in t.traverse())


python_times = {}
eqsls_times = {}
lnn_times = {}
birth_times = {}

# phylocom_times = {}


gc.disable()

for t, tree in enumerate(input_trees):
    print(t, tree)

    # copy the .ages file to "ages" in the current working directory
    shutil.copyfile(f"phylocom_tests/{tree}.ages", "ages")

    python_times[tree] = []
    eqsls_times[tree] = []
    lnn_times[tree] = []
    birth_times[tree] = []
    # phylocom_times[tree] = []


    for i in range(20):
        print(i, "", end="")

        # EQS-L
        gc.collect()
        start = time.perf_counter()

        with open(f"phylocom_tests/{tree}.phylo") as f:
            tre = ete4.Tree(f.read(), parser=1)

        tree_dating.assign_dates_from_file(tre, "ages")
        tree_dating.remove_inconsistent_dates(tre)

        tree_dating.impute_missing_dates(tre, l=1)

        tree_dating.compute_branch_lengths(tre)

        # write to null for fair comparison with Phylocom
        with open(os.devnull, "w") as devnull:
            with contextlib.redirect_stdout(devnull):
                sys.stdout.write(tre.write(parser=1, format_root_node=True))

        python_times[tree].append(time.perf_counter() - start)

        # EQS-LS
        gc.collect()
        start = time.perf_counter()

        with open(f"phylocom_tests/{tree}.phylo") as f:
            tre = ete4.Tree(f.read(), parser=1)

        tree_dating.assign_dates_from_file(tre, "ages")
        tree_dating.remove_inconsistent_dates(tre)

        tree_dating.impute_missing_dates(tre, use_fitted_alpha=True)

        tree_dating.compute_branch_lengths(tre)

        # write to null for fair comparison with Phylocom
        with open(os.devnull, "w") as devnull:
            with contextlib.redirect_stdout(devnull):
                sys.stdout.write(tre.write(parser=1, format_root_node=True))

        eqsls_times[tree].append(time.perf_counter() - start)

        # LnN
        gc.collect()
        start = time.perf_counter()

        with open(f"phylocom_tests/{tree}.phylo") as f:
            tre = ete4.Tree(f.read(), parser=1)

        tree_dating.assign_dates_from_file(tre, "ages")
        tree_dating.remove_inconsistent_dates(tre)

        tree_dating.impute_missing_dates(tre, use_logN_model=True)

        tree_dating.compute_branch_lengths(tre)

        # write to null for fair comparison with Phylocom
        with open(os.devnull, "w") as devnull:
            with contextlib.redirect_stdout(devnull):
                sys.stdout.write(tre.write(parser=1, format_root_node=True))

        lnn_times[tree].append(time.perf_counter() - start)

        # Birth model
        gc.collect()
        start = time.perf_counter()

        with open(f"phylocom_tests/{tree}.phylo") as f:
            tre = ete4.Tree(f.read(), parser=1)

        tree_dating.assign_dates_from_file(tre, "ages")
        tree_dating.remove_inconsistent_dates(tre)

        tree_dating.impute_missing_dates(tre, use_birth_model=True, rng=rng)

        tree_dating.compute_branch_lengths(tre)

        # write to null for fair comparison with Phylocom
        with open(os.devnull, "w") as devnull:
            with contextlib.redirect_stdout(devnull):
                sys.stdout.write(tre.write(parser=1, format_root_node=True))

        birth_times[tree].append(time.perf_counter() - start)


        # call Phylocom on the command line
        # if t >= 8:
        #     # only do first 8 trees for Phylocom
        #     continue

        # gc.collect()
        # start = time.perf_counter()
        # subprocess.run(
        #     ["/Users/Jonathan/Library/CloudStorage/Dropbox/Imperial/Tree_of_Life/Open_Tree/python/mee-clean/dated-complete-tree/figures/figure7/phylocom",
        #      "bladj", "-f",
        #      f"phylocom_tests/{tree}.phylo"],
        #     cwd="/Users/Jonathan/Library/CloudStorage/Dropbox/Imperial/Tree_of_Life/Open_Tree/python/mee-clean/dated-complete-tree/figures/figure7",
        #     check=False,
        #     stdout=subprocess.DEVNULL,
        # )
        # phylocom_times[tree].append(time.perf_counter() - start)

    print(f"Python: {[round(t, 4) for t in python_times[tree]]}")
    print(f"EQS-LS: {[round(t, 4) for t in eqsls_times[tree]]}")
    print(f"LnN: {[round(t, 4) for t in lnn_times[tree]]}")
    print(f"Birth: {[round(t, 4) for t in birth_times[tree]]}")
    # if tree in phylocom_times:
    #     print(f"Phylocom: {[round(t, 4) for t in phylocom_times[tree]]}")


# remove the temporary "ages" file after all benchmarks finish
if os.path.exists("ages"):
    os.remove("ages")


# write out results
# import pickle
# with open('benchmarking_results_20-.pickle', 'wb') as f:
#     pickle.dump((tree_sizes, python_times, phylocom_times, eqsls_times, lnn_times, birth_times), f, pickle.HIGHEST_PROTOCOL)

import pickle
with open('benchmarking_results_20-faster.pickle', 'wb') as f:
    pickle.dump((tree_sizes, python_times, eqsls_times, lnn_times, birth_times), f, pickle.HIGHEST_PROTOCOL)

# import pickle
# with open('benchmarking_python_only.pickle', 'wb') as f:
#     pickle.dump(python_times, f, pickle.HIGHEST_PROTOCOL)
