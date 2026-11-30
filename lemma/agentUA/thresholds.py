"""s*(n) thresholds for symmetric qubit families (exact S_n reduction, schur_q.py).
s_up : smallest s with lambda_max(T_v) on the complement of the forced eigenspace = 1  (v stops being an anchor)
s_two: smallest s with lambda_min(T_v) = -1 (two-sided / tensor-stable bound fails)."""
import numpy as np, sys, time
from scipy.optimize import brentq
from schur_q import SymReduced
from core import dicke
def fam(name, n):
    if name == 'W': return dicke(n, 1, d=2)
    if name == 'D2': return dicke(n, 2, d=2)
    if name == 'Dhalf': return dicke(n, n // 2, d=2)
    if name == 'GHZ2':
        v = np.zeros(2 ** n); v[0] = v[-1] = 1; return v
def vals(v, n, s):
    S = SymReduced(v, s, n); ev, evd = S.spectrum(); return ev.min(), evd.max()
def thr(v, n, which, lo=0.02, hi=0.4999):
    # f > 0 means the property has failed
    f = (lambda s: vals(v, n, s)[1] - 1) if which == 'up' else (lambda s: -(vals(v, n, s)[0] + 1))
    fhi = f(hi)
    if fhi < 0: return float('nan')    # still fine at s -> 1/2
    return brentq(f, lo, hi, xtol=1e-5)
if __name__ == '__main__':
    ns = [int(x) for x in sys.argv[1].split(',')]; fams = sys.argv[2].split(',')
    for n in ns:
        for name in fams:
            if name == 'D2' and n < 3: continue
            v = fam(name, n); t = time.time()
            lo, hi = vals(v, n, 0.4)
            su = thr(v, n, 'up'); s2 = thr(v, n, 'two')
            print(f"n={n:2d} {name:5s}: at s=2/5 spec=[{lo:.5f}, top {hi:.5f}]   s_up*={su:.5f}  s_two*={s2:.5f}  [{time.time()-t:.0f}s]", flush=True)
