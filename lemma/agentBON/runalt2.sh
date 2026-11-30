for a in "6 3 10 2" "5 4 10 2" "4 5 20 2" "9 2 8 2" "4 6 10 2" "4 2 200 3 real" "5 2 200 3 real" "6 2 100 3 real"; do python altsearch.py $a | tail -1; done > alt_b.log 2>&1
