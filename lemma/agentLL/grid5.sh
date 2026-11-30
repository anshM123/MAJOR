for l in 0.4,-0.2 0.4,0 0.3,0.1 0.35,-0.05; do python dlam.py 3 5 $l; done > logs/grid5a.log 2>&1 &
for l in 0.2,0.4 0.4,0.2 0.3,-0.1 0.25,0.25; do python dlam.py 3 5 $l; done > logs/grid5b.log 2>&1 &
wait
