#!/bin/bash
cd /home/user/MAJOR/lemma/agentAMAH2
for t in 2/3 1 zero 0.3; do
 for K in 2 3; do
  python3 -I t1_adv.py $t $K 8 1 free 1.0,0.8
  python3 -I t1_adv.py $t $K 8 2 free 1.4,0.5
  python3 -I t1_adv.py $t $K 6 3 free
  python3 -I t1_adv.py $t $K 6 4 bell 1.0,1.0
  python3 -I t1_adv.py $t $K 6 5 bell2 0.9,0.7
  python3 -I t1_adv.py $t $K 6 6 bell3 1.2,1.2
  python3 -I t1_adv.py $t $K 6 7 prodov 1.0,0.6
  python3 -I t1_adv.py $t $K 6 8 ent 0.8,1.1
 done
done
