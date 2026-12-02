#!/bin/bash
# adversarial runs of the candidate splits (general frames) at t = 2/3
cd "$(dirname "$0")"
for mode in linF linR lin tail true; do
  for nd in "3 2" "4 2" "5 2" "3 3"; do
    set -- $nd
    timeout 1500 python3 -I oadv.py $1 $2 2/3 $mode 3 1 250 0.05 gen
  done
done
