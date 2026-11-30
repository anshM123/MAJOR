import numpy as np, sys, time
from schur_q import SymReduced
from core import dicke
s=float(sys.argv[1]); ns=[int(x) for x in sys.argv[2].split(',')]
for n in ns:
    for k in range(1, n//2+1):
        S=SymReduced(dicke(n,k,d=2), s, n)
        ev,evd=S.spectrum()
        print(f"s={s} n={n} D({n},{k}) dimA={len(S.idx)}: min {ev.min():.5f} max {ev.max():.6f} top(defl) {evd.max():.5f} [{S.time:.1f}s]",flush=True)
