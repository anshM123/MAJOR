"""Brief idea 1: shape of h along great circles n(t) = cos t f1 + sin t f2 (f1 perp f2).
Compare h(t) with the best 'trig-quadratic' A + B cos2t + C sin2t (the restriction of a Hermitian form):
report whether h - (least-squares trig-quadratic) changes sign, and the sign of 2nd differences of h and of sqrt(h)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(13); t = np.linspace(0, np.pi, 181)
stats = dict(h_cvx=0, h_ccv=0, h_mixed=0, C_cvx=0, C_ccv=0, C_mixed=0, sub_tq=0, sup_tq=0, both_tq=0); N = 0
for it in range(120):
    r = int(rng.integers(3, 6)); P = rand_psi(r, rng)
    if it % 2: P[:, :, 1:] *= rng.uniform(.05, .4)
    P = normP(P); Ms = Mmats(P)
    F = np.linalg.qr(rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)))[0]
    hv = np.array([hn(Ms, np.cos(s)*F[:, 0] + np.sin(s)*F[:, 1]) for s in t]); Cv = np.sqrt(hv)
    if hv.max() < 1e-6: continue
    N += 1
    for nm, y in (('h', hv), ('C', Cv)):
        d2 = y[2:] - 2*y[1:-1] + y[:-2]; tol = 1e-9
        if (d2 >= -tol).all(): stats[nm+'_cvx'] += 1
        elif (d2 <= tol).all(): stats[nm+'_ccv'] += 1
        else: stats[nm+'_mixed'] += 1
    A = np.column_stack([np.ones_like(t), np.cos(2*t), np.sin(2*t)]); c = np.linalg.lstsq(A, hv, rcond=None)[0]; res = hv - A @ c
    if res.max() < 1e-9: stats['sub_tq'] += 1
    elif res.min() > -1e-9: stats['sup_tq'] += 1
    else: stats['both_tq'] += 1
print('circles with h not ~0:', N); print(stats)
