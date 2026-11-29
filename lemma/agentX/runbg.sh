#!/bin/bash
cd /home/user/MAJOR/lemma/agentX || exit 1
(for s in 30 31; do OMP_NUM_THREADS=1 timeout 1500 python3 t5.py $s c 3 0.01; done) > t5_c3.log 2>&1 &
(OMP_NUM_THREADS=1 timeout 2400 python3 t5.py 40 r 6 0.01) > t5_D6.log 2>&1 &
wait
