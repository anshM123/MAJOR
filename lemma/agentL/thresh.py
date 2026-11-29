"""Most negative alpha for which the covariant Faisal mechanism (L=aTr I+bT, M=cTr I+e id) is feasible."""
import numpy as np, sys, warnings
from scipy.optimize import minimize_scalar
warnings.filterwarnings('ignore')
from sdp import Problem, params
d = int(sys.argv[1]); P = Problem(d)
def f(alpha):
    def negt(b):
        t, q, st = P.solve(*params(d, alpha, b), solver='SCS')
        return 10.0 if t is None else -t
    bs = np.linspace(-1, alpha, 12)[:-1]
    vals = [negt(b) for b in bs]
    k = int(np.argmin(vals))
    lo, hi = bs[max(k-1, 0)], bs[min(k+1, len(bs)-1)] if k+1 < len(bs) else alpha - 1e-6
    r = minimize_scalar(negt, bounds=(lo, hi), method='bounded', options={'xatol': 1e-4})
    return -min(r.fun, min(vals)), (r.x if r.fun < min(vals) else bs[k])
lo, hi = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (-1.0/d*0.3, -0.9)
tlo, blo = f(lo); thi, bhi = f(hi)
print("d=%d f(%.3f)=%.4g  f(%.3f)=%.4g" % (d, lo, tlo, hi, thi), flush=True)
for it in range(int(sys.argv[4]) if len(sys.argv) > 4 else 16):
    mid = (lo+hi)/2; tm, bm = f(mid)
    print("  alpha=%.6f t=%.4g b*=%.4f" % (mid, tm, bm), flush=True)
    if tm >= 0: lo, blo = mid, bm
    else: hi = mid
print("RESULT d=%d alpha*=%.6f (alpha*d=%.5f, NPT threshold -1/d=%.5f) b*=%.4f e*=%.4f" %
      (d, lo, lo*d, -1/d, blo, params(d, lo, blo)[3]), flush=True)
