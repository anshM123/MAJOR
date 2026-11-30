#!/bin/bash
# seeded G1 searches (Gram-penalty), sequential
cd /home/user/MAJOR/lemma/agentG1
for s in ABS_sec1_thick_12 K4_thick_11 K4_thick_30.5 thick_n4_+-+- F3_saturated skew_n4; do
  python g1gram.py 4 2 7 absg pts/seed_$s.pt 0.3 >> logs/seed_n4.log 2>&1
done
for s in PV_sec1_r1_s.5_n5 skew_n5; do
  python g1gram.py 5 2 7 absg pts/seed_$s.pt 0.3 >> logs/seed_n5.log 2>&1
done
