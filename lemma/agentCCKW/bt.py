"""Test BT:  sum_pi C^2(rho^pi) <= sum_pi G(rho_pi) + B(x)   (normalised rho on L(2) x B(3)),
rho_pi = (I x K_pi) rho (I x K_pi)^dag, K_pi = diag(sqrt x_{pi a}, sqrt x_{pi b}) on plane pi,
G(sigma) = max over bases {e,f} of C^2 of |p_f s_e - p_e s_f|^2/(p_e p_f (p_e+p_f)),  B(x) = sum_pi f(D_pi) - f(I).
rules: half (x = 1/2), sqrt (x_{(ab),a} = sqrt m_b/(sqrt m_b + sqrt m_c)).   usage: bt.py N seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import lhs, T, PAULI, planes
from roof import roof
d = 3
def steerE(rho, E):
    R4 = rho.reshape(2, d, 2, d); M = np.einsum('ba,lamb->lm', E, R4)   # Tr_B[(I x E) rho]
    return np.real(np.trace(M)), np.array([np.real(np.trace(P @ M)) for P in PAULI])
def f(rho, E):
    p, s = steerE(rho, E); return s @ s/p if p > 1e-15 else 0.0
def Gplane(rho, pl, xa, xb, ng=48):
    a, b = pl; best = 0
    for th in np.linspace(0, np.pi/2, ng):
        for ph in np.linspace(0, 2*np.pi, 2*ng, endpoint=False):
            e = np.zeros(d, complex); g = np.zeros(d, complex)
            e[a] = np.sqrt(xa)*np.cos(th); e[b] = np.sqrt(xb)*np.sin(th)*np.exp(1j*ph)
            g[a] = -np.sqrt(xa)*np.sin(th); g[b] = np.sqrt(xb)*np.cos(th)*np.exp(1j*ph)
            pe, se = steerE(rho, np.outer(e, e.conj())); pf, sf = steerE(rho, np.outer(g, g.conj()))
            if pe*pf > 1e-14: best = max(best, np.sum((pf*se - pe*sf)**2)/(pe*pf*(pe+pf)))
    return best
def xrule(m, rule):
    x = {}
    for (a, b) in planes(d):
        c = 3 - a - b
        for (u, v, w) in ((a, b, c), (b, a, c)):
            x[(a, b), u] = 0.5 if rule == 'half' else np.sqrt(m[v])/(np.sqrt(m[v]) + np.sqrt(m[w]))
    return x
def bt(rho, rule):
    m = np.real(np.diag(np.trace(rho.reshape(2, d, 2, d), axis1=0, axis2=2)))
    x = xrule(m, rule); rhs = -f(rho, np.eye(d))
    for (a, b) in planes(d):
        D = np.zeros((d, d)); D[a, a] = x[(a, b), a]; D[b, b] = x[(a, b), b]
        rhs += f(rho, D) + Gplane(rho, (a, b), x[(a, b), a], x[(a, b), b])
    return rhs
if __name__ == '__main__':
    N = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2]))
    files = [f for f in os.listdir('.') if f.startswith('adv3_2_') and f.endswith('.npy')]
    for t in range(N + len(files)):
        if t < len(files): rho = np.load(files[t]); tag = files[t]
        else:
            rk = rng.integers(1, 7); G = rng.standard_normal((6, rk)) + 1j*rng.standard_normal((6, rk)); rho = G @ G.conj().T; rho /= np.trace(rho).real; tag = f'rank {rk}'
        L = lhs(rho, d); bh = bt(rho, 'half'); bs = bt(rho, 'sqrt'); V = T(rho, d) - roof(rho, d, rng=rng)[0]
        print(f'{tag}: sumC2 {L:.5f}  BT(half) {bh:.5f}  BT(sqrt) {bs:.5f}  V {V:.5f}', flush=True)
