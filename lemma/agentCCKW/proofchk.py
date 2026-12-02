"""Numerical checks of every step in PROOF.md.  python3 -I proofchk.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import conc, compress, planes, T, lhs, J
from roof import roof
from bt import Gplane            # qubit-plane V/p (two-outcome formula, grid)
rng = np.random.default_rng(2026)
def rnd(shape): return rng.standard_normal(shape) + 1j*rng.standard_normal(shape)
def marg(psi, keep):             # psi tensor with axes (L, B1, ..., Bn); return rho on (L, B_keep), order L first
    n = psi.ndim; ax = [0, keep]; rest = [i for i in range(n) if i not in ax]
    A = np.transpose(psi, ax + rest).reshape(psi.shape[0]*psi.shape[keep], -1); return A @ A.conj().T
def trrr(r): return np.real(np.trace(r @ J @ r.conj() @ J))
print('=== Step N2 (Lambda^2 identity, n = 2): sum_pi Tr(rho^pi rho~^pi) over both sites == 4 det rho_L')
err = 0; worst = 0
for (d1, d2) in [(3, 3), (3, 4), (2, 5), (4, 4)]:
    for t in range(200):
        psi = rnd((2, d1, d2)); psi /= np.linalg.norm(psi)
        r1 = marg(psi, 1); r2 = marg(psi, 2); M = psi.reshape(2, -1); Tv = 4*np.real(np.linalg.det(M @ M.conj().T))
        s = sum(trrr(compress(r1, d1, p)) for p in planes(d1)) + sum(trrr(compress(r2, d2, p)) for p in planes(d2))
        err = max(err, abs(s - Tv))
        c2 = lhs(r1, d1) + lhs(r2, d2); worst = max(worst, c2/Tv)
print(f'  max |identity error| = {err:.2e};  max cCKW ratio (random, n=2) = {worst:.4f}')
print('=== Step F (filter scaling): C((I x D) s (I x D)^dag) = |det D| C(s)')
e = 0
for t in range(300):
    G = rnd((4, rng.integers(1, 5))); s = G @ G.conj().T; D = rnd((2, 2)); K = np.kron(np.eye(2), D)
    e = max(e, abs(conc(K @ s @ K.conj().T) - abs(np.linalg.det(D))*conc(s)))
print(f'  max error {e:.2e}')
print('=== Step W (weights): x_{ab,a} = m_b + m_a/2 gives m_a/x_b + m_b/x_a <= 4/3, closed form gap')
e = 0; mx = 0
for t in range(100000):
    m = rng.dirichlet(np.ones(3)*rng.choice([0.2, 1, 5])); a, b = 0, 1
    xa, xb = m[b] + m[a]/2, m[a] + m[b]/2; v = m[a]/xb + m[b]/xa; mx = max(mx, v)
    r = m[a]/m[b]; e = max(e, abs((4/3 - v) - 2*(r-1)**2/(3*(2*r+1)*(r+2))))
print(f'  max value {mx:.6f} (<= 4/3 = 1.333333);  closed-form gap error {e:.1e};  vertex sums: x_(ab),a + x_(ac),a = m_b+m_c+m_a = 1')
print('=== Step OV (qubit B):  C^2(s) <= V(s) = T - R  for random 2x2 states (OV lemma)')
w = -9
for t in range(40):
    G = rnd((4, rng.integers(1, 5))); s = G @ G.conj().T; s /= np.trace(s).real
    w = max(w, conc(s)**2 - (T(s, 2) - roof(s, 2, rng=rng)[0]))
print(f'  max C^2 - V = {w:.2e}  (<= 0 expected)')
print('=== Step BR+main lemma: V(rho) >= sum_pi c_pi C_pi^2 >= (3/4) sum_pi C_pi^2, qutrit B, random + saved near-tight states')
files = sorted(f for f in os.listdir('.') if f.startswith('adv3_2_') and f.endswith('.npy'))
w1 = 9; w2 = 9; w3 = 9
for t in range(25 + len(files)):
    if t < len(files): rho = np.load(files[t])
    else:
        G = rnd((6, rng.integers(1, 7))); rho = G @ G.conj().T; rho /= np.trace(rho).real
    m = np.real(np.diag(np.trace(rho.reshape(2, 3, 2, 3), axis1=0, axis2=2)))
    V = T(rho, 3) - roof(rho, 3, rng=rng)[0]
    br = 0; cc = 0
    for (a, b) in planes(3):
        xa, xb = m[b] + m[a]/2, m[a] + m[b]/2; C2 = conc(compress(rho, 3, (a, b)))**2
        cc += xa*xb/(xa*m[a] + xb*m[b])*C2
        br += Gplane(rho, (a, b), xa, xb, ng=24)       # = V(sigma_pi)/Tr sigma_pi  (lower bound, grid)
    w1 = min(w1, V - br); w2 = min(w2, br - cc); w3 = min(w3, V - 0.75*lhs(rho, 3))
print(f'  min [V - sum_pi V(sigma_pi)/p_pi] = {w1:.2e} (branching, >= 0)')
print(f'  min [sum_pi V(sigma_pi)/p_pi - sum_pi c_pi C_pi^2] = {w2:.2e} (OV per branch, >= 0)')
print(f'  min [V - (3/4) sum_pi C_pi^2] = {w3:.2e} (main lemma, >= 0)')
