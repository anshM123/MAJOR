#!/bin/bash
cd /home/user/MAJOR/lemma/agentTPA
run() { python3 -I adv.py "$@" 2>&1 | grep -E "ADV|Error|ERR"; }
( for t in 2/3 0.7071 0.9 1.0 0.5 0.3; do run 2 2 $t P1 tpa 3 11 300; done; run 2 3 2/3 P1 tpa 2 12 300; run 2 3 1.0 P1 tpa 2 12 300 ) &
( for t in 2/3 0.7071 0.9 1.0 0.55; do run 3 2 $t P1 tpa 2 13 300; done; run 3 2 2/3 P1 tpareal 2 14 300 ) &
( for t in 2/3 0.8 1.0; do run 4 2 $t P1 tpa 2 15 300; done; run 3 3 2/3 P1 tpa 1 16 200 ) &
( run 5 2 2/3 P1 tpa 1 17 200; run 5 2 1.0 P1 tpa 1 18 200; run 4 2 2/3 P1 tpafix 2 19 300 ) &
wait
