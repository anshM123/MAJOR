#!/bin/bash
cd /home/user/MAJOR/lemma/agentSHD
for which in T1 T2; do
 for n in 3 4 5 6 7; do for st in rand ghzpm dicke wcore; do for seed in 1 2; do
   python3 -I adv.py $n 2 $which 3 $seed $st; done; done; done
 for n in 3 4; do for st in rand ghzpm wcore; do for seed in 1 2; do
   python3 -I adv.py $n 3 $which 3 $seed $st; done; done; done
done
