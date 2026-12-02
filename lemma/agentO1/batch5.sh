#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 2 3 2/3 Pk free 1 5 150; run 3 2 0.7071 Pk free 1 5 150 ) &
( run 2 2 2/3 P1 prodchi0 2 5 200; run 2 2 2/3 P1 free 1 5 150 ) &
wait
