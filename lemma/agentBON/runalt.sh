for a in "4 2 200 1" "5 2 200 1" "6 2 100 1" "7 2 50 1" "8 2 20 1" "4 3 100 1" "5 3 40 1" "4 4 40 1"; do python altsearch.py $a | tail -1; done > alt_a.log 2>&1
