#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 4 2 2/3 O1 prodphi 2 8 200; run 5 2 2/3 O1 prodphi 1 8 120 ) &
( run 4 2 0.7071 O1 prodphi 1 8 200; run 3 3 2/3 O1 prodphi 1 8 120 ) &
wait
