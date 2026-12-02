#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 2 2 2/3 Pk free 2 4 200; run 3 2 2/3 Pk free 1 4 150 ) &
( run 2 2 2/3 P1 prodall 3 4 200; run 3 2 2/3 Pk prodphi 2 4 150 ) &
wait
