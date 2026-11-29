#!/bin/bash
cd /home/user/MAJOR/lemma/agentX || exit 1
(for s in 1 2 3 4; do OMP_NUM_THREADS=1 timeout 900 python3 t7.py $s r 3 0.001 0.5 rand; done) > t7_e05.log 2>&1 &
(for s in 1 2 3 4; do OMP_NUM_THREADS=1 timeout 900 python3 t7.py $s r 3 0.001 0.2 rand; done) > t7_e02.log 2>&1 &
wait
