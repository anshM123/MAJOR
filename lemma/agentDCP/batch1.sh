for r in 0.01 0.03 0.1 0.3 0.6; do python dsearch.py 3 $r 6 11 b1 > logs/b1_n3_r$r.log 2>&1; done &
for r in 0.003 0.05 0.2; do python dsearch.py 3 $r 6 12 b1 > logs/b1_n3_r$r.log 2>&1; done &
for r in 0.03 0.3; do python dsearch.py 4 $r 3 13 b1 > logs/b1_n4_r$r.log 2>&1; done &
for r in 0.1 0; do python dsearch.py 4 $r 3 14 b1 > logs/b1_n4_r$r.log 2>&1; done &
wait
