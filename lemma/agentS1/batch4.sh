#!/bin/bash
cd /home/user/MAJOR/lemma/agentS1
python3 -I ahs.py 3 2 2/3 1 free 3 5 300 x strong 2>&1 | grep AHS
python3 -I ahs.py 2 3 2/3 1 free 3 5 300 x strong 2>&1 | grep AHS
python3 -I ahs.py 4 2 '1/2**0.5' 1 prod 2 5 300 x strong 2>&1 | grep AHS
