#!/bin/bash
cd /home/user/MAJOR/lemma/agentY
export OMP_NUM_THREADS=2
for job in "haar 0" "real 1" "haar 1" "nearprod 0" "real 2" "haar 2"; do
  python run_k3_one.py $job 0.002 > log_k3_${job// /_}.txt 2>&1
done
