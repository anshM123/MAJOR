#!/bin/bash
cd /home/user/MAJOR/lemma/agentAMAH2
for K in 6 9; do
 for t in 2/3 1; do
  python3 -I t1_adv.py $t $K 5 11 free 1.0,0.8
  python3 -I t1_adv.py $t $K 5 12 free 1.4,1.2
  python3 -I t1_adv.py $t $K 4 13 bell 1.0,1.0
  python3 -I t1_adv.py $t $K 4 14 prodov 1.0,0.6
  python3 -I t1_adv.py $t $K 4 15 bell3 1.2,1.2
 done
done
