#!/bin/bash
cd /home/user/MAJOR/lemma/agentSYM
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for n in 3 5 6 7; do for s in 2/5 1/2; do python3 run_symrange.py $n $s 10; done; done > symrange_runs.log 2>&1
for s in 2/5 1/2; do python3 run_symrange.py 8 $s 6; done >> symrange_runs.log 2>&1
