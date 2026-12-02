#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 3 2 2/3 P1 prodall 2 7 200; run 5 2 2/3 P1 prodall 1 7 150; run 3 3 2/3 P1 prodall 1 7 150 ) &
( run 4 2 0.7071 P1 prodall 2 7 200; run 2 3 2/3 P1 prodall 2 7 200; run 6 2 2/3 P1 prodall 1 7 100 ) &
( run 3 2 2/3 S4w free 1 7 150; run 2 3 2/3 S4w free 1 7 150; run 4 2 2/3 S4w prodphi 1 7 150 ) &
wait
