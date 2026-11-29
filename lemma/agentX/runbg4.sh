#!/bin/bash
cd /home/user/MAJOR/lemma/agentX || exit 1
(for s in 21 22 23 24 25 26; do OMP_NUM_THREADS=1 timeout 900 python3 t7.py $s r 3 0.0001 0.5 rand; done) > t7_e05b.log 2>&1 &
wait
