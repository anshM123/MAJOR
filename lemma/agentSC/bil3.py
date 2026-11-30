import sys, itertools
from bil import supB
n, d = int(sys.argv[1]), int(sys.argv[2]); kk = [float(a) for a in sys.argv[3:]]
k = {}
for r in range(1, n+1):
    for J in itertools.combinations(range(n), r):
        k[J] = 1.0 if r == 1 else kk[r-2]
print(n, d, kk, "sup|B| =", round(supB(k, n, d, starts=8)[0], 5), flush=True)
