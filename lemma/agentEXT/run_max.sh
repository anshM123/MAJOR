#!/bin/bash
cd /home/user/MAJOR/lemma/agentEXT
(python3 -I crit_t1.py 4 2 max 40 1 > max_n4_d2.out; python3 -I crit_t1.py 5 2 max 40 1 > max_n5_d2.out; python3 -I crit_t1.py 6 2 max 25 1 > max_n6_d2.out; python3 -I crit_t1.py 7 2 max 15 1 > max_n7_d2.out) &
(python3 -I crit_t1.py 3 3 max 40 1 > max_n3_d3.out; python3 -I crit_t1.py 4 3 max 25 1 > max_n4_d3.out; python3 -I crit_t1.py 5 3 max 10 1 > max_n5_d3.out) &
wait
