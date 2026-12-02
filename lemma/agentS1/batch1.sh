#!/bin/bash
cd /home/user/MAJOR/lemma/agentS1
run() { python3 -I adv.py "$@" 2>&1 | grep ADV; }
( run 4 2 2/3 K2 free 2 2 300; run 4 2 2/3 Kb prod 2 2 300 ) &
( run 4 2 2/3 K2 prod 2 2 300; run 4 2 2/3 Kb free 2 2 300 ) &
( run 2 3 2/3 K2 free 2 2 300; run 2 3 2/3 Kb free 2 2 300; run 2 3 2/3 K free 2 2 300 ) &
( run 5 2 2/3 K2 prod 1 2 200 ) &
wait
