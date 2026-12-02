import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
import bt
from lib import lhs, planes
d = 3
def Gopt(rho, pl, xa, xb):
    a, b = pl
    def neg(v):
        th, ph = v; e = np.zeros(d, complex); g = np.zeros(d, complex)
        e[a] = np.sqrt(xa)*np.cos(th); e[b] = np.sqrt(xb)*np.sin(th)*np.exp(1j*ph)
        g[a] = -np.sqrt(xa)*np.sin(th); g[b] = np.sqrt(xb)*np.cos(th)*np.exp(1j*ph)
        pe, se = bt.steerE(rho, np.outer(e, e.conj())); pf, sf = bt.steerE(rho, np.outer(g, g.conj()))
        return -np.sum((pf*se - pe*sf)**2)/(pe*pf*(pe+pf)) if pe*pf > 1e-14 else 0
    best = 0
    for th in np.linspace(0.05, 1.5, 12):
        for ph in np.linspace(0, 6, 12):
            o = minimize(neg, [th, ph], method='Nelder-Mead', options={'xatol': 1e-12, 'fatol': 1e-15}); best = max(best, -o.fun)
    return best
bt.Gplane = lambda rho, pl, xa, xb, ng=0: Gopt(rho, pl, xa, xb)
rho = np.load(sys.argv[1]); print('sumC2', lhs(rho, d), 'BT half', bt.bt(rho, 'half'), 'BT sqrt', bt.bt(rho, 'sqrt'))
