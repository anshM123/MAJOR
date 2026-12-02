#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1M2
for t in 0.6666666666666666 0.7071067811865476 1.0; do
  python3 -I opt.py 3 2 $t 10 free S4p
  python3 -I opt.py 3 2 $t 10 free AQ
done > batch_m3.out 2>&1 &
( for t in 0.6666666666666666 0.7071067811865476; do
  python3 -I opt.py 4 2 $t 6 free S4p
  python3 -I opt.py 4 2 $t 6 free AQ
done; python3 -I opt.py 2 3 0.7071067811865476 10 free S4p; python3 -I opt.py 2 3 1.0 10 free AQ ) > batch_m4.out 2>&1 &
( python3 -I thresh.py 3 2 free O1 0.70 0.83 8 ; python3 -I thresh.py 3 2 diag O1 0.70 0.83 8 ) > thr_m3.out 2>&1 &
wait
