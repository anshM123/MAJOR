#!/bin/bash
cd /home/user/MAJOR/lemma/agentX || exit 1
(for s in 5 6; do OMP_NUM_THREADS=1 timeout 1500 python3 t7.py $s r 4 0.001 0.2 rand; done; OMP_NUM_THREADS=1 timeout 900 python3 t7.py 7 c 3 0.001 0.2 rand; OMP_NUM_THREADS=1 timeout 900 python3 t7.py 8 r 3 0.001 0.87 cov) > t7_more.log 2>&1 &
wait
