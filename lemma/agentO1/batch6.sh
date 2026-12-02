#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 3 2 2/3 P1 prodchi0 2 6 200; run 4 2 2/3 P1 prodchi0 1 6 150 ) &
( run 2 3 2/3 P1 prodchi0 2 6 200; run 3 2 2/3 Pk free 1 6 150 ) &
wait
