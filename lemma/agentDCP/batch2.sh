(for r in 0.01 0.1 0.6; do python slsqp.py 3 $r 4 21 absg > logs/sq_absg_n3_r$r.log 2>&1; done) &
(for r in 0.03 0.3 1.0; do python slsqp.py 3 $r 4 22 absg > logs/sq_absg_n3_r$r.log 2>&1; done) &
(for r in 0.01 0.1 0.5; do python slsqp.py 3 $r 3 23 dcp > logs/sq_dcp_n3_r$r.log 2>&1; done) &
(for r in 0.003 0.05 0.2; do python slsqp.py 3 $r 3 24 negg > logs/sq_negg_n3_r$r.log 2>&1; done) &
wait
