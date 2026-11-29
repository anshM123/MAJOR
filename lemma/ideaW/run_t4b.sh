for args in "2 0.05 0.072" "2 0.1 0.127" "2 0.02 0.1" "2 0.02 0.3" "3 0.02 0.3" "3 0.1 0.0465"; do
  set -- $args
  python3 test4_constrained_adv.py $1 $2 $3 10 6000 0.05 > t4g_k$1_d$2_tau$3.log 2>&1
done
