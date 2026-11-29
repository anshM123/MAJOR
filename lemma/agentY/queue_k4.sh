#!/bin/bash
cd /home/user/MAJOR/lemma/agentY
export OMP_NUM_THREADS=1
while pgrep -f "run_charge.py 4 ghz,w,pw" > /dev/null; do sleep 20; done
python run_charge.py 4 wt_0.1,wt_0.03,dicke2t,eps,w012 > /dev/null 2>&1
python run_charge.py 3 wt_0.3,wt_0.1,wt_0.03,ghz,dicke2,dicke2t,w012 > /dev/null 2>&1
