P="python psearch.py"
( for w in "0 0.01" "0 0.03" "0 0.1" "0.1 0.3" "0.3 1"; do $P 3 4 31 dcp $w rand; done; for w in "0 0.01" "0 0.1" "0.3 1"; do $P 3 3 32 absg $w rand; done; $P 3 4 33 dcp 0 0.03 "CP cex tau=.05" 0.3; $P 3 3 34 negg 0 1 rand ) > logs/b3_s1.log 2>&1 &
( for sd in "ABS sec1 (n4)" "skew n4" "K4 base" "F3 saturated" "thick n4 (+-+-)" "ABS sec1 thick 1/2" "K4 thick (1,1)"; do $P 4 2 41 dcp 0 1 "$sd" 0.3; done; $P 4 2 42 dcp 0 0.05 "K4 thick (3,0.5)" 0.3 ) > logs/b3_s2.log 2>&1 &
( for sd in "ABS sec1 (n4)" "K4 base" "F3 saturated" "thick n4 (+-+-)"; do $P 4 2 43 absg 0 1 "$sd" 0.3; done; for w in "0 0.03" "0 0.1" "0.1 0.5"; do $P 4 2 44 dcp $w rand; done ) > logs/b3_s3.log 2>&1 &
( $P 5 2 51 dcp 0 1 "skew n5" 0.3; $P 5 2 52 dcp 0 1 "PV sec1 r2 s1 n5" 0.3; $P 5 2 53 dcp 0 0.1 rand; $P 5 1 54 absg 0 1 "PV sec1 r1 s.5 n5" 0.3 ) > logs/b3_s4.log 2>&1 &
wait
