#!/bin/bash
cd /home/user/MAJOR/lemma/agentY
export OMP_NUM_THREADS=1
python run_adv.py sym3 1 30 1e4 150 0.1 > /dev/null 2>&1
python run_adv.py wghz 0 30 1e4 150 0.1 > /dev/null 2>&1
python run_adv.py sym3 2 30 1e4 150 0.1 > /dev/null 2>&1
