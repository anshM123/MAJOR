#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error"; }
( run 2 2 2/3 S4 free 2 1 200; run 3 2 2/3 S4 free 1 1 200; run 3 2 2/3 S4 prodphi 2 1 200 ) &
( run 2 2 2/3 S4p free 2 1 200; run 3 2 2/3 S4p free 1 1 200; run 3 2 2/3 S4p prodphi 2 1 200 ) &
( run 2 2 2/3 CG free 2 1 200; run 3 2 2/3 CG free 1 1 200; run 3 2 2/3 CG prodphi 2 1 200 ) &
( run 2 2 2/3 AQ free 2 1 200; run 3 2 2/3 AQ free 1 1 200; run 2 2 2/3 Osplit free 2 1 200 ) &
wait
