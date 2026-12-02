#!/bin/bash
cd /home/user/MAJOR/lemma/agentS1
run() { python3 -I adv.py "$@" 2>&1 | grep ADV; }
( run 2 2 2/3 S1p free 3 7 400; run 3 2 2/3 S1p free 3 7 400; run 2 3 2/3 S1p free 2 7 300; run 4 2 '1/2**0.5' S1p prod 2 7 300 ) &
( run 2 2 2/3 S1p prod 3 7 400; run 3 2 2/3 S1p prod 3 7 400; run 4 2 2/3 S1p prod 2 7 300 ) &
( run 4 2 2/3 S1p free 2 7 300; run 3 3 2/3 S1p prod 1 7 200 ) &
( run 5 2 2/3 S1p prod 1 7 200; run 3 2 '1/2**0.5' S1p free 2 7 300 ) &
wait
