#!/bin/bash
cd /home/user/MAJOR/lemma/agentTPA
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 2 2 0.99 Pk tpa 2 31 300; run 2 2 0.95 Pk tpa 2 32 300; run 2 2 0.99 O1 tpa 2 33 300 ) &
( run 2 2 0.99 P1 tpa 2 34 300; run 2 2 0.95 P1 tpa 3 35 300; run 3 3 0.6667 P1 tpa 1 36 200 ) &
wait
