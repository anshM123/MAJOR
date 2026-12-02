"""T7: affinity in t, checked directly.
(a) For fixed frame/alpha/beta/phases, [sum_S t^|S| ell_S(C_S) + 2 t s1 s2]/t is affine in t.
(b) g(t) = min over (alpha/beta ratio, phases) of that expression; check g >= 0 on [0,1] for tight frames
    found by the adversarial searches, and compare with the AH slack computed from the definitions."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from acore import ell, rc, quantities
here = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(8)

def F(u0, u1, v0, v1, r, ph, t):
    al, be = np.cos(r), np.sin(r)
    A = al*np.outer(u0, v0.conj()); B = be*np.outer(u1, v1.conj())
    Cs = [A+np.exp(1j*p)*B for p in ph]
    sv = np.linalg.svd(Cs[0], compute_uv=False)
    tot = t*ell(Cs[0], 3, 3, 'A')+t*ell(Cs[1], 3, 3, 'B')+t*t*ell(Cs[2], 3, 3, 'AB')+2*t*sv[0]*sv[1]
    return tot/t

# (a) affinity
mx = 0
for _ in range(30):
    u0, u1, v0, v1 = [rc(9, rng=rng) for _ in range(4)]
    r = rng.uniform(0, np.pi/2); ph = rng.uniform(0, 2*np.pi, 3)
    ts = np.array([0.1, 0.4, 0.7, 1.0, 1.6])
    vals = np.array([F(u0, u1, v0, v1, r, ph, t) for t in ts])
    coef = np.polyfit(ts, vals, 1)
    mx = max(mx, np.abs(np.polyval(coef, ts)-vals).max()/(1+np.abs(vals).max()))
print(f'(a) max deviation from affine fit: {mx:.2e}')

# (b) frames from the adversarial searches
def gmin(fr, t):
    u0, u1, v0, v1 = fr
    f = lambda p: F(u0, u1, v0, v1, p[0], p[1:], t)
    return min(minimize(f, np.r_[rng.uniform(0, np.pi/2), rng.uniform(0, 2*np.pi, 3)], method='Nelder-Mead',
                        options=dict(xatol=1e-11, fatol=1e-14, maxiter=6000)).fun for _ in range(6))
for fn in ('best_t0.667.npy', 'best_t1.000.npy', 'best_t1.200.npy', 'best_t0.300.npy'):
    p = os.path.join(here, fn)
    if not os.path.exists(p):
        continue
    fr = list(np.load(p))
    out = []
    for t in (0.05, 0.3, 2/3, 1.0, 1.1, 1.2, 1.5):
        zS, e0, e1, DU, DV = quantities(*fr, 3, 3, t)
        slack = t*DU*DV+np.sqrt(max(e0*e1, 0))-sum(abs(z) for z in zS.values())
        out.append(f't={t:.2f}: g={gmin(fr, t):+.1e} AHslack={slack:+.1e}')
    print(fn, '\n   ' + '\n   '.join(out))
