#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 2 2 2/3 O1 prodall 6 3 300; run 4 2 2/3 O1 prodall 4 3 300 ) &
( run 3 2 2/3 O1 prodall 6 3 300; run 2 3 2/3 O1 prodall 4 3 300 ) &
wait
