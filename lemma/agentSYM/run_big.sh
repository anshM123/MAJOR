#!/bin/bash
# sequential large-n driver (each call uses 4 processes)
cd /home/user/MAJOR/lemma/agentSYM
for job in "24 1/2 20 3000" "24 2/5 7 3000" "30 1/2 12 2500" "30 2/5 4 2500" "40 1/2 8 1500" "40 2/5 4 1200"; do
  set -- $job
  SECONDS=0
  python3 opt_sym.py $1 $2 $3 $1 3 $4 > opt_n$1_s${2/\//o}.log 2>&1
  echo "time ${SECONDS}s" >> opt_n$1_s${2/\//o}.log
done
