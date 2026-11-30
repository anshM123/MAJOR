#!/bin/bash
cd /home/user/MAJOR/lemma/agentSYM
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for n in 40 60 80; do for fam in zero spin rand; do
  python3 sparse_gram.py $n 1/2 $fam 4 5 $n
done; done > sparse_gram_half.log 2>&1
for n in 80; do for fam in zero spin rand; do
  python3 sparse_gram.py $n 2/5 $fam 3 4 $n
done; done > sparse_gram_25.log 2>&1
