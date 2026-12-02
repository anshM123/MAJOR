#!/bin/bash
cd /home/user/MAJOR/lemma/agentS1
( python3 -I ahs.py 3 2 2/3 1 free 3 3 300 x strong; python3 -I ahs.py 5 2 2/3 1 prod 2 3 200; python3 -I adv.py 5 2 2/3 S1 prod 1 3 200 ) 2>&1 | grep -E "AHS|ADV" &
( python3 -I ahs.py 3 3 2/3 1 prod 2 3 200; python3 -I ahs.py 3 2 '1/2**0.5' 1 free 3 3 300; python3 -I adv.py 3 3 2/3 S1 free 1 3 200 ) 2>&1 | grep -E "AHS|ADV" &
( python3 -I ahs.py 4 2 2/3 1 free 2 3 300; python3 -I ahs.py 3 2 2/3 2 free 3 3 300; python3 -I adv.py 6 2 2/3 S1 prod 1 3 150 ) 2>&1 | grep -E "AHS|ADV" &
( python3 -I ahs.py 4 2 2/3 1 prod 2 3 300 x strong; python3 -I adv.py 4 2 '1/2**0.5' S1 free 2 3 300; python3 -I adv.py 7 2 2/3 S1 prod 0 3 100 ) 2>&1 | grep -E "AHS|ADV" &
wait
