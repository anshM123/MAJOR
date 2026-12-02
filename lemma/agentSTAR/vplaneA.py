"""(A): V_A(x) = V_coarse(x) + sum_pi c_pi(x) C_pi^2,  c_pi = 1/(m_a/x_pi,b + m_b/x_pi,a)  (branch-wise OV, keep between term)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, glob
from scipy.optimize import minimize
from slib import *
from vplane import Vcoarse, Vplane
def xs_of(y):
    x = 1/(1+np.exp(-np.clip(np.asarray(y), -40, 40)))
    return {(0, 1): (x[0], x[1]), (0, 2): (1-x[0], x[2]), (1, 2): (1-x[1], 1-x[2])}
def VA_x(s, Cs, y):
    tot = np.real(np.trace(s)); m = np.real(np.diag(np.einsum('lalb->ab', s.reshape(2, 3, 2, 3))))/tot
    out = 0; Es = []
    for k, ((a, b), (xa, xb)) in enumerate(xs_of(y).items()):
        E = np.zeros((3, 3)); E[a, a] = xa; E[b, b] = xb; Es.append(E)
        if Cs[k] > 0: out += Cs[k]**2/(m[a]/xb + m[b]/xa)
    return out + Vcoarse(s, Es)/tot**0  # s normalised by caller
def VA(s, Cs, rng, starts=6):
    return -min(minimize(lambda y: -VA_x(s, Cs, y), 3*rng.standard_normal(3), method='Nelder-Mead', options={'maxiter': 2000, 'xatol': 1e-8, 'fatol': 1e-12}).fun for _ in range(starts))
if __name__ == '__main__':
    rng = np.random.default_rng(4)
    files = sorted(glob.glob('../agentCCKW/adv3_2_*.npy')) + sorted(glob.glob('../agentCCKW/adv1_3_A_*.npy')) + ['../agentCCKW/pv_counter.npy']
    for f in files + ['np_3_1e-3.npy', 'np3_2_6_1e-3.npy', 'npT_3_9_1e-2.npy', 'npT_4_9_1e-2.npy']:
        if not os.path.exists(f): continue
        a = np.load(f); s = sigma(a) if a.ndim == 3 else a; s = s/np.trace(s).real; P = psi_of_sigma(s)
        Cs = [conc(P, p) for p in PL]
        print(f'{os.path.basename(f):18s} sumC2 {sum(c*c for c in Cs):.6f}  V_A {VA(s, Cs, rng):.6f}', flush=True)
