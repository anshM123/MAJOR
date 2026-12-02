#!/bin/bash
cd /home/user/MAJOR/lemma/agentO1
( python3 -I symo1.py 8 2/3 2 1; python3 -I symo1.py 16 2/3 2 1; python3 -I symo1.py 12 0.7071 2 1 ) &
( python3 -I symo1.py 12 2/3 2 1; python3 -I symo1.py 24 2/3 1 1; python3 -I symo1.py 20 0.7071 1 1 ) &
wait
