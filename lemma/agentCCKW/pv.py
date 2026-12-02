"""Test PV:  sum_pi p(P_pi) G(P_pi) <= G(I) = V(rho),  and the qubit lemma C^2(rho^pi) <= p(P_pi) G(P_pi).
G(P_pi) (qubit plane) = max over orthonormal bases {e,f} of the plane of |p_f s_e - p_e s_f|^2/(p_e p_f (p_e+p_f)).
usage: pv.py ntrials seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import conc, compress, planes, T, PAULI
from roof import roof
d = 3
def steer(rho, e):   # unnormalised steered L-state for E = e e^dag (B part)
    R4 = rho.reshape(2, d, 2, d); return np.einsum('a,lamb,b->lm', e.conj(), R4, e)
def ps(M): return np.real(np.trace(M)), np.array([np.real(np.trace(P @ M)) for P in PAULI])
def Gplane(rho, pl, ngrid=60):
    best = 0; a, b = pl
    for th in np.linspace(0, np.pi/2, ngrid):
        for ph in np.linspace(0, 2*np.pi, 2*ngrid, endpoint=False):
            e = np.zeros(d, complex); f = np.zeros(d, complex)
            e[a] = np.cos(th); e[b] = np.sin(th)*np.exp(1j*ph); f[a] = -np.sin(th); f[b] = np.cos(th)*np.exp(1j*ph)
            pe, se = ps(steer(rho, e)); pf, sf = ps(steer(rho, f))
            v = np.sum((pf*se - pe*sf)**2)/(pe*pf*(pe+pf) + 1e-300); best = max(best, v)
    return best
N = int(sys.argv[1]); rng = np.random.default_rng(int(sys.argv[2])); worst = -9; worstq = -9
for t in range(N):
    rk = rng.integers(1, 7)
    G = rng.standard_normal((6, rk)) + 1j*rng.standard_normal((6, rk)); rho = G @ G.conj().T; rho /= np.trace(rho).real
    lhs = 0; qb = 0
    for pl in planes(d):
        P = np.zeros((d, d)); P[pl[0], pl[0]] = P[pl[1], pl[1]] = 1
        pP = np.real(np.trace(steer(rho, np.eye(d)[pl[0]]) + steer(rho, np.eye(d)[pl[1]])))
        g = Gplane(rho, pl); lhs += pP*g
        qb = max(qb, conc(compress(rho, d, pl))**2 - pP*g)
    V = T(rho, d) - roof(rho, d, rng=rng)[0]
    worst = max(worst, lhs - V); worstq = max(worstq, qb)
    print(f'rank {rk}: sum p G = {lhs:.5f}   V >= {V:.5f}   PV slack {V-lhs:+.2e}   qubit-lemma max(C^2-pG) {qb:.1e}', flush=True)
print('max PV violation', worst, ' max qubit-lemma violation', worstq)
