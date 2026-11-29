#!/bin/bash
cd /home/user/MAJOR/lemma/agentY
export OMP_NUM_THREADS=1
while pgrep -f "run_sym3.py" > /dev/null; do sleep 20; done
python run_advc.py 3 11 5 25 150 > /dev/null 2>&1
python run_advc.py 3 12 7 25 150 > /dev/null 2>&1
python run_advc.py 4 13 6 25 150 > /dev/null 2>&1
python run_advc.py 4 14 8 25 150 > /dev/null 2>&1
python run_advc.py 3 15 9 25 150 > /dev/null 2>&1
