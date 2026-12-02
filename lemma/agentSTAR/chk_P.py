"""dense check of V_plane (grid over x in (0,1)^3 + Nelder-Mead refinement) vs sumC2 and V."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../agentCCKW')))
import numpy as np
from scipy.optimize import minimize
from slib import *
from vplane import Vplane_x
from roof import roof
rng = np.random.default_rng(9)
P = np.load(sys.argv[1]); P = P/np.linalg.norm(P); s = sigma(P); L = lhs(P)
g = np.linspace(0.01, 0.99, 25); best = (-1, None)
logit = lambda x: np.log(x/(1-x))
for a in g:
    for b in g:
        for c in g:
            y = logit(np.array([a, b, c])); v = Vplane_x(s, y, rng)
            if v > best[0]: best = (v, y)
vals = [best[0]]
for k in range(8):
    y0 = best[1] + 0.3*rng.standard_normal(3)*(k > 0)
    o = minimize(lambda y: -Vplane_x(s, y, rng), y0, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14, 'maxiter': 5000}); vals.append(-o.fun)
R, _ = roof(s, 3, rng=rng, starts=6)
print(f'sumC2 {L:.9f}  V_plane(grid) {best[0]:.9f}  V_plane(refined) {max(vals):.9f}  diff {max(vals)-L:.3e}  V(roof) {Tval(P)-R:.9f}  x* {1/(1+np.exp(-best[1]))}')
