for ws in G1 G2 G3 t=0.5 t=0.8; do python3 -I adv.py 3 2 $ws 12 1 | tail -1; done
for ws in G1 G2 G3 t=0.5; do python3 -I adv.py 3 3 $ws 8 2 | tail -1; done
for ws in G1 G2 G3 G4; do python3 -I adv.py 4 2 $ws 8 3 | tail -1; done
