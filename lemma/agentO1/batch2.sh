#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 2 2 2/3 S4e free 2 2 200; run 3 2 2/3 S4e free 1 2 150 ) &
( run 2 2 2/3 AQ1 free 2 2 200; run 3 2 2/3 AQ1 free 1 2 150 ) &
( run 2 2 2/3 S4w free 1 2 200; run 2 2 2/3 AQh free 2 2 200 ) &
wait
