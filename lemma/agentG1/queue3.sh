#!/bin/bash
cd /home/user/MAJOR/lemma/agentG1
python g1fast.py 6 1 5 pts/seed_thick_n6_++++.pt 0.3 150 >> logs/gf_n6.log 2>&1
python g1fast.py 6 1 6 rand 0 150 >> logs/gf_n6.log 2>&1
