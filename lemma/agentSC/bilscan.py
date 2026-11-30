import sys, itertools, numpy as np
from bil import supB
n, d = 3, int(sys.argv[1])
res = []
for k2 in [-1.5, -1.0, -0.75, -0.5, -0.25, 0.0]:
    for k3 in [-1.0, 0.0, 1.0, 2.0, 3.0]:
        k = {}
        for r in range(1, n+1):
            for J in itertools.combinations(range(n), r):
                k[J] = 1.0 if r == 1 else (k2 if r == 2 else k3)
        v = supB(k, n, d, starts=6)[0]
        print(f"k2={k2:5.2f} k3={k3:5.2f}  sup|B|={v:.4f}", flush=True)
