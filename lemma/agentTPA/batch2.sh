#!/bin/bash
cd /home/user/MAJOR/lemma/agentTPA
run() { python3 -I advx.py "$@" 2>&1 | grep -E "ADVX|Error"; }
( run tpa1s 2 2 1.0 30 1; run tpa1s 3 2 1.0 20 2; run tpa1s 2 3 1.0 20 3; run tpa1s 3 2 2/3 20 4; run tpa1s 4 2 1.0 10 5 ) &
( run split 3 2 1.0 30 6; run split 3 2 2/3 20 7; run tpa3 3 2 1.0 20 8; run tpa3 4 2 1.0 10 9; run hs 3 2 0.7071 20 10; run hs 2 3 2/3 20 11 ) &
wait
