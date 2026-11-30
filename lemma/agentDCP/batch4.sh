E="python esearch.py"
( for d in 0.05 0.3; do for w in "0 0.03" "0 0.1" "0.1 0.5" "0.5 1"; do $E 3 3 61 dcp $w $d; done; done ) > logs/b4_dcp_n3.log 2>&1 &
( for d in 0.05 0.3; do for w in "0 0.1" "0.1 0.5" "0.5 1"; do $E 3 3 62 fo1 $w $d; $E 3 2 63 ma $w $d; done; done ) > logs/b4_fo1_n3.log 2>&1 &
wait
( for d in 0.05 0.3; do for w in "0 0.05" "0.2 0.6" "0.6 1"; do $E 4 2 64 dcp $w $d; done; done ) > logs/b4_dcp_n4.log 2>&1 &
( for d in 0.05 0.3; do for w in "0 0.1" "0.5 1"; do $E 4 2 65 fo1 $w $d; done; done; $E 4 2 66 dcp 0 1 0.1 "K4 thick (1,1)" 0.2; $E 4 2 66 dcp 0 0.3 0.1 "K4 thick (3,0.5)" 0.2 ) > logs/b4_fo1_n4.log 2>&1 &
wait
