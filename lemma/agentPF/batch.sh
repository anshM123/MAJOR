E="python3 esearch.py"
( for w in "0.5 0.9" "0.9 1"; do $E 3 2 71 fo1 $w 0.01; done; for w in "0 0.1" "0.1 0.5" "0.5 0.9" "0.9 1"; do $E 4 2 72 fo1 $w 0.05; done ) > logs/c1.log 2>&1 &
( for sd in "ABS sec1 (n4)" "skew n4" "K4 base" "K4 thick (1,1)" "thick n4 (+-+-)" "ABS sec1 thick 1/2"; do $E 4 1 73 fo1 0 1 0.02 "$sd" 0.3; done ) > logs/c2.log 2>&1 &
( $E 5 1 74 fo1 0 0.5 0.05; $E 5 1 75 fo1 0.5 1 0.05 ) > logs/c3.log 2>&1 &
( for sd in "skew n5" "PV sec1 r2 s1 n5" "PV sec1 r1 s.5 n5"; do $E 5 1 76 fo1 0 1 0.02 "$sd" 0.3; done ) > logs/c4.log 2>&1 &
wait
