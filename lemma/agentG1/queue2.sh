#!/bin/bash
cd /home/user/MAJOR/lemma/agentG1
python qsearch.py 3 3 9 0.1 >> logs/q_n3b.log 2>&1
python qsearch.py 4 2 9 0.05 >> logs/q_n4.log 2>&1
python wsearch.py 5 1 3 >> logs/w_n5.log 2>&1
