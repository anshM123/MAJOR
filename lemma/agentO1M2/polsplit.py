"""test the polarisation route for (S4'): Psi_pm = a A0 +- b A1 (phases o_U,o_V>=0), f, g functionals of N_E(Psi)=||Pi_E kron(Psi,Psi) Pi_E||"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from m2lib import *
m, d = 2, 2; D = d**m
_cache = {}
def ops(t):
    if t not in _cache:
        b = brute(ket('00'), ket('00'), ket('00'), ket('00'), m, d, t)
        _cache[t] = (b['G'], [b['Pi'](E) for E in range(1 << m)])
    return _cache[t]
def NE(Psi, Pis):
    M = np.kron(Psi, Psi)
    return np.array([np.linalg.norm(P@M@P) for P in Pis])
def route(v, t, ratio=None):
    p0, p1, c0, c1 = v
    ph = lambda x, y: y*np.exp(-1j*np.angle(np.vdot(x, y)))
    p1 = ph(p0, p1); c1 = ph(c0, c1)
    q = QX(p0, p1, c0, c1, m, d, t)
    G, Pis = ops(t); Ah = G - np.eye(D*D)
    A0 = np.kron(p0, c0); A1 = np.kron(p1, c1)
    e00, e11 = q['e00'], q['e11']
    if ratio is None: ratio = (e11/e00)**0.25 if e00 > 1e-14 and e11 > 1e-14 else 1.0
    a, b = ratio, 1/ratio
    pc = popc(m); kap = (1-t)/t
    om_f = np.array([t**k if k % 2 == 0 else -(2*t-1)*t**(k-1) for k in pc])
    om_g = np.array([t**k if k % 2 == 0 else (2*t-1)*t**(k-1) for k in pc])
    res = {}
    for s in (1, -1):
        Psi = a*A0 + s*b*A1
        n = np.vdot(Psi, Psi).real; E = np.vdot(Psi, Ah@Psi).real
        N = NE(Psi.reshape(D, D), Pis)
        res[s] = (n, E, N)
    n, E, N = res[1]; Lp = n - kap*E - om_f@N
    n, E, N = res[-1]; Lm = om_g@N - n - kap*E
    return Lp, Lm, Lp+Lm, 4*a*b*q['gapS4p'], q
if __name__ == '__main__':
    rng = np.random.default_rng(5)
    for t in [2/3, 1/np.sqrt(2)]:
        mx = [-9, -9, -9]; viol = 0
        for it in range(2000):
            k = it % 3
            if k == 0: v = [randstate(4, rng) for _ in range(4)]
            elif k == 1:
                b0 = [randstate(4, rng), randstate(4, rng)]; eps = 10**rng.uniform(-3, 0)
                v = [b0[0], unit(b0[0]+eps*randstate(4, rng)), b0[1], unit(b0[1]+eps*randstate(4, rng))]
            else:
                v = [kron(randstate(2, rng), randstate(2, rng)), randstate(4, rng), kron(randstate(2, rng), randstate(2, rng)), randstate(4, rng)]
            Lp, Lm, L, g4, q = route(v, t)
            mx = [max(mx[0], Lp), max(mx[1], Lm), max(mx[2], L)]
            if L < g4 - 1e-9: viol += 1
        print(f"t={t:.4f} max L+={mx[0]:.3e} max L-={mx[1]:.3e} max(L+ + L-)={mx[2]:.3e}  consistency viol {viol}")
