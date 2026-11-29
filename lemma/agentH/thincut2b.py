# cutting planes, one-sided thin: K = k_1..k_{n-1} (x) P_w, L = l_1..l_n all free
import numpy as np, sys
from rep2 import *
from thincut2 import base_cuts, Pw, I3, herm_form
n = int(sys.argv[1]); rng = np.random.default_rng(1)
R = Relax2(n); thetas = np.linspace(0, np.pi/4, 9)
cuts = base_cuts(R, n, thetas); res = solve_lp(R, extra=cuts); print('start', res.fun, flush=True)
def terms(ks, ls, P, sign):
    K = F2(list(ks)+[P], None); Kb = F2(list(ks)+[P], None, conj=True)
    L = F2(list(ls), None); Lb = F2(list(ls), None, conj=True)
    return [(1.0, K, L), (float(sign), Kb, Lb)]
def val(Lf, ks, ls, P, sign): return np.real(q_loc_value(Lf, terms(ks, ls, P, sign)))
cr = lambda *s: rng.standard_normal(s) + 1j*rng.standard_normal(s)
for it in range(15):
    Lf = R.full(res.x); best = None
    for th in thetas[::2]:
        for sign in (-1, 1):
            for trial in range(3):
                ks = [cr(3,3) for _ in range(n-1)]; ls = [cr(3,3) for _ in range(n)]
                if trial == 0: ks = [I3.astype(complex)]*(n-1); ls = [I3.astype(complex)]*(n-1) + [Pw(th).astype(complex)]
                for sw in range(8):
                    for s in range(n-1):
                        def f(v): kk = list(ks); kk[s] = v; return val(Lf, kk, ls, Pw(th), sign)
                        w, V = np.linalg.eigh(herm_form(f, (3,3))); ks[s] = V[:,0].reshape(3,3)
                    for s in range(n):
                        def f(v): ll = list(ls); ll[s] = v; return val(Lf, ks, ll, Pw(th), sign)
                        w, V = np.linalg.eigh(herm_form(f, (3,3))); ls[s] = V[:,0].reshape(3,3)
                v = val(Lf, ks, ls, Pw(th), sign)
                if best is None or v < best[0]: best = (v, ks, ls, th, sign)
    print('it', it, 'most violated', best[0], flush=True)
    if best[0] > -1e-10: break
    row = q_loc_row(R, terms(best[1], best[2], Pw(best[3]), best[4])); cuts.append(row/np.abs(row).max())
    res = solve_lp(R, extra=cuts); print('  LP', res.fun, flush=True)
