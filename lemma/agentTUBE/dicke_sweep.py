"""Sweep the sign-flip Dicke family over m and delta with warm starts (see dicke_family.py)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from dicke_family import Dicke

def opt(dk, delta, starts, Lam=1e5):
    K = dk.K
    sgn = (-1.0) ** np.arange(K + 1)
    def obj(x):
        f = x + 0j; g = f * sgn
        d2 = 1 - (abs(f[0]) ** 2 / np.vdot(f, f).real) ** 2
        return (dk.sigma(f, g) - 1) + Lam * (d2 - delta ** 2) ** 2
    best = None
    for x0 in starts:
        r = minimize(obj, x0, method='BFGS', options={'maxiter': 2000, 'gtol': 1e-11})
        f = r.x / np.linalg.norm(r.x)
        d2, _ = dk.dist2(f + 0j, (f * sgn) + 0j)
        sg = dk.sigma(f + 0j, f * sgn + 0j)
        ratio = (sg - 1) / d2
        if best is None or ratio < best[0]:
            best = (ratio, sg, np.sqrt(d2), f)
    return best

ms = [int(x) for x in sys.argv[1].split(',')]
deltas = [float(x) for x in sys.argv[2].split(',')]
K = int(sys.argv[3]) if len(sys.argv) > 3 else 5
rng = np.random.default_rng(0)
prev = {}
for m in ms:
    Km = min(K, m)
    dk = Dicke(m, Km)
    row = []
    for dl in deltas:
        starts = []
        for sc in ((0.6,) if os.environ.get("FAST") else (0.3, 0.6, 1.0, 1.5)):
            x = np.zeros(Km + 1); x[0] = 1
            x[1:] = sc * dl * rng.standard_normal(Km) * 0.4 ** np.arange(Km)
            starts.append(x)
        x = np.zeros(Km + 1); x[0] = 1; x[1] = dl; starts.append(x)
        for key in (dl,):
            if key in prev:
                xp = np.zeros(Km + 1); L = min(len(prev[key]), Km + 1); xp[:L] = prev[key][:L]; starts.append(xp)
        b = opt(dk, dl, starts)
        prev[dl] = b[3]
        row.append(b)
        print(f"m={m:4d} delta={dl:.2f}: ratio={b[0]:.5f} d={b[2]:.4f} R/mu={b[1]:.6f} f={np.round(b[3][:5],4)}", flush=True)
