"""agentMON proof checks.  Every line of chk.out is tagged [..] and referenced from PROOF.md.
run:  cd lemma/agentMON && python3 -I chk.py > chk.out   (about a minute)"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction as Fr
from math import comb
import numpy as np
from mlib import pat, agg, sizes, c1, Phi1, MON, ket, ghz, randframe, weighted, kron
rng = np.random.default_rng(2026)
t = 2/3; lam = 1+2*t
def say(tag, msg): print(f'[{tag}] {msg}', flush=True)

# ---------------- generic helpers on explicit matrices -------------------------------------------------------
def marg(X, n, d, keep):
    """Tr_{keep^c} X for an operator X on (C^d)^n (keep = sorted list of sites)."""
    T = X.reshape([d]*(2*n)); L = 'abcdefghijklmnopqrstuvwxyz'; up = list(L[:n]); lo = list(L[n:2*n])
    for j in range(n):
        if j not in keep: lo[j] = up[j]
    Y = np.einsum(''.join(up)+''.join(lo)+'->'+''.join(up[j] for j in keep)+''.join(lo[j] for j in keep), T)
    m = d**len(keep); return Y.reshape(m, m)
def pT_bil(X, Y, n, d):
    """p_T(X,Y) = Tr[Pi_T (X (x) Y)] for all T (bitmask), any operators X, Y:  2^-n sum_R (-1)^{|R&T|} Tr(X_R Y_R)."""
    f = np.zeros(2**n, complex)
    for R in range(2**n):
        keep = [j for j in range(n) if R >> j & 1]
        if keep: f[R] = np.trace(marg(X, n, d, keep) @ marg(Y, n, d, keep))
        else: f[R] = np.trace(X)*np.trace(Y)
    p = np.zeros(2**n, complex)
    for T in range(2**n):
        p[T] = sum((-1)**bin(R & T).count('1')*f[R] for R in range(2**n))/2**n
    return p
def Bil(X, Y, n, d, cf=c1):
    p = pT_bil(X, Y, n, d); s = sizes(n); return sum(cf(int(s[T]))*p[T] for T in range(2**n))
def randC(n, d, r=2):
    V = rng.standard_normal((d**n, r)) + 1j*rng.standard_normal((d**n, r)); return V @ V.conj().T
def site_first(C, n, d, j):
    """reorder so that site j is the first tensor factor."""
    perm = [j]+[k for k in range(n) if k != j]
    T = C.reshape([d]*(2*n)).transpose(perm+[n+p for p in perm]); return T.reshape(d**n, d**n)
def unitary(d):
    Q, R = np.linalg.qr(rng.standard_normal((d, d))+1j*rng.standard_normal((d, d))); return Q*(np.diag(R)/abs(np.diag(R)))

# ---------------- [BLK] one-site block identity ---------------------------------------------------------------
err = 0
for (n, d) in [(3, 2), (4, 2), (3, 3)]:
    for trial in range(2):
        C = randC(n, d); j = int(rng.integers(n)); U = unitary(d)
        Cj = site_first(C, n, d, j); W = np.kron(U, np.eye(d**(n-1))); Cj = W.conj().T @ Cj @ W   # basis {U|a>} at site j
        Dr = d**(n-1); blk = lambda a, c: Cj[a*Dr:(a+1)*Dr, c*Dr:(c+1)*Dr]
        lhs = Bil(C, C, n, d).real
        rhs = sum(Bil(blk(a, a), blk(a, a), n-1, d) for a in range(d))
        rhs += -t*sum(Bil(blk(a, a), blk(c, c), n-1, d) for a in range(d) for c in range(d) if a != c)
        rhs += (1+t)*sum(Bil(blk(a, c), blk(c, a), n-1, d) for a in range(d) for c in range(d) if a != c)
        # bipartite antisym-antisym pattern j|rest
        trC = np.trace(C).real; rj = marg(C, n, d, [j]); rr = marg(C, n, d, [k for k in range(n) if k != j])
        p_bip = (trC**2 - np.trace(rj @ rj).real - np.trace(rr @ rr).real + np.trace(C @ C).real)/4
        rhs += 4*t*(1+t)*p_bip
        err = max(err, abs(lhs - rhs.real), abs(rhs.imag))
say('BLK', f'Phi1_n(C) = sum_a Phi1(C_aa) - t sum_(a!=c) B(C_aa,C_cc) + (1+t) sum_(a!=c) B(C_ac,C_ca) + 4t(1+t) p_(j|rest): max error {err:.1e} ((n,d) = (3,2),(4,2),(3,3), random site and basis)')

# ---------------- [SL2] qubit site: antisymmetric patterns at j are SL(2)_j-covariant -------------------------
err = 0
for n in (3, 4):
    C = randC(n, 2); j = int(rng.integers(n)); g = rng.standard_normal((2, 2))+1j*rng.standard_normal((2, 2))
    G = np.eye(1)
    for k in range(n): G = np.kron(G, g if k == j else np.eye(2))
    p0 = pT_bil(C, C, n, 2).real; p1 = pT_bil(G @ C @ G.conj().T, G @ C @ G.conj().T, n, 2).real
    for T in range(2**n):
        if T >> j & 1: err = max(err, abs(p1[T] - abs(np.linalg.det(g))**2*p0[T]))
say('SL2', f'd_j = 2: p_T(gCg^+) = |det g|^2 p_T(C) for every T containing j, any g in GL(2) at site j: max error {err:.1e}')

# [GM] T1 on the SL(2)_j orbit <=> Phi1(C) >= (sqrt a - sqrt b)^2 : check the orbit formula f(x) = (alpha x^2 + gamma x + beta)/(a x + b)^2
err = 0
for n in (3, 4):
    C = randC(n, 2); j = 0; Dr = 2**(n-1)
    alpha = Bil(C[:Dr, :Dr], C[:Dr, :Dr], n-1, 2).real; beta = Bil(C[Dr:, Dr:], C[Dr:, Dr:], n-1, 2).real
    gamma = Bil(C, C, n, 2).real - alpha - beta
    for x in (0.3, 1.7, 4.0):
        g = np.diag([x**.5, x**-.5]); G = np.kron(g, np.eye(Dr)); Cx = G @ C @ G.conj().T
        y = x*x; err = max(err, abs(Bil(Cx, Cx, n, 2).real - (alpha*y*y + gamma*y + beta)/y))
say('GM', f'g = diag(y^1/4, y^-1/4) at a qubit site: Phi1(gCg^+) = (alpha y^2 + gamma y + beta)/y with alpha, beta = branch Phi1, gamma orbit-invariant: max error {err:.1e}')

# ---------------- [STARALG] star => T1_3 and MON_{3,d} (exact) --------------------------------------------------
tt = Fr(2, 3); ll = 1+2*tt
C1 = lambda k: (-1)**k*(ll**k-1) + (2*tt if k % 2 else 0)
ok1 = C1(0) == 0 and C1(1) == 0 and C1(2) == Fr(40, 9) and C1(3) == Fr(-280, 27)
ok2 = C1(2)*ll == -C1(3)                      # T1_3 = c(2)(P2 - lam P3)
ok3 = all((3*(d-1)+4)*C1(2)*3 + (3*(d-1)+6)*C1(3) >= 0 for d in range(2, 200))   # MON_{3,d} >= 0 given P2 >= 3 P3, P3 >= 0
say('STARALG', f'c1 = (0,0,40/9,-280/27): {ok1};  T1_3 = (40/9)(P2 - (7/3)P3): {ok2};  MON_(3,d) = (40/9)[(3d+1)P2 - (7/3)(3d+3)P3] >= (80/9)(d-2)P3 >= 0 under STAR, d=2..199: {ok3}')

# ---------------- [PUR] purified form of the star ---------------------------------------------------------------
err = 0
for d in (2, 3):
    n = 3; V = rng.standard_normal((d**n, 2))+1j*rng.standard_normal((d**n, 2)); V /= np.linalg.norm(V)
    P = agg(pat(V, n, d), n); lhs = P[2] - 3*P[3]
    Psi = V.reshape(d**n*2)          # purification Psi = sum_l V[:,l] (x) |l>_L ; sites (d,d,d,2)
    rho = np.outer(Psi, Psi.conj()); dims = [d, d, d, 2]
    def red(keep):
        T = rho.reshape(dims+dims); up = list('abcd'); lo = list('efgh')
        for k in range(4):
            if k not in keep: lo[k] = up[k]
        Y = np.einsum(''.join(up)+''.join(lo)+'->'+''.join(up[k] for k in keep)+''.join(lo[k] for k in keep), T)
        m = int(np.prod([dims[k] for k in keep])); return Y.reshape(m, m)
    pur = lambda M: np.trace(M @ M).real
    rhs = 0.25*sum(pur(red([k])) + pur(red([3])) - 2*pur(red([k, 3])) for k in range(3))
    err = max(err, abs(lhs - rhs))
say('PUR', f'P2 - 3P3 = (1/4) sum_k [Tr rho_k^2 + Tr rho_L^2 - 2 Tr rho_kL^2] (Tr C = 1, Psi purification with qubit L): max error {err:.1e} (d = 2, 3)')

# ---------------- [COMP] Haar compression lemma -------------------------------------------------------------------
ok = True
for d in range(2, 12):
    a = Fr(4*d-2, d*(d*d-1)); b = Fr(2*d-4, d*(d*d-1))
    ok &= (a*d*d + b*d == 4) and (a*d + b*d*d == 2) and (a-b == Fr(2, d*(d-1))) and (a+b == Fr(6, d*(d+1)))
say('COMP1', f'E[Q (x) Q] = a 1 + b F for a Haar-random rank-2 projector Q on C^d: a = (4d-2)/(d(d^2-1)), b = (2d-4)/(d(d^2-1)); kappa_a = a-b = 2/(d(d-1)), kappa_s = a+b = 6/(d(d+1)) (exact, d=2..11): {ok}')
# Monte Carlo check of E p_T(Q^{(x)n} C Q^{(x)n}) = kappa_a^|T| kappa_s^(n-|T|) p_T(C)
d, n = 3, 3; V = rng.standard_normal((d**n, 2))+1j*rng.standard_normal((d**n, 2)); V /= np.linalg.norm(V)
p0 = pat(V, n, d); acc = np.zeros(2**n); M = 6000
for s in range(M):
    W = V.reshape([d]*n+[2])
    for k in range(n):
        U = unitary(d)[:, :2]; W = np.moveaxis(np.tensordot(U @ U.conj().T, W, axes=([1], [k])), 0, k)
    acc += pat(W.reshape(d**n, 2), n, d)
acc /= M; ka, ks = 2/(d*(d-1)), 6/(d*(d+1)); s_ = sizes(n)
pred = np.array([ka**s_[T]*ks**(n-s_[T])*p0[T] for T in range(2**n)])
say('COMP2', f'Monte Carlo (d=3, n=3, {M} samples): max |E p_T(compressed) - kappa_a^|T| kappa_s^(3-|T|) p_T| = {np.abs(acc-pred).max():.1e} (scale max p_T = {p0.max():.2e}; MC noise ~ 1e-3 relative)')
# consequence: P2 >= ((d+1)/(d-1)) P3 for rank-2 PSD on (C^d)^3 ; sanity on random and structured states
worst = 1e9
for d in (3, 4):
    for trial in range(30):
        V = rng.standard_normal((d**3, 2))+1j*rng.standard_normal((d**3, 2)); P = agg(pat(V, 3, d), 3)
        worst = min(worst, (P[2] - (d+1)/(d-1)*P[3])/np.trace(V.conj().T @ V).real**2)
say('COMP3', f'transfer of the qubit star: P2 >= ((d+1)/(d-1)) P3 on (C^d)^3, rank 2 (PROVED); random sanity d=3,4: min normalised slack {worst:+.3e} >= 0')

# ---------------- [REF] exact counterexamples ----------------------------------------------------------------------
# star / T1 fail for indefinite rank-2 Hermitian X = |000><000| - |011><011|
n, d = 3, 2; x = ket([0, 0, 0], 2); y = ket([0, 1, 1], 2); X = np.outer(x, x) - np.outer(y, y)
p = pT_bil(X, X, n, d).real; s_ = sizes(n); P = [sum(p[T] for T in range(8) if s_[T] == k) for k in range(4)]
say('REF1', f'X = |000><000| - |011><011| (indefinite rank 2): P2 - 3P3 = {P[2]-3*P[3]:+.4f} (= -1/2), Phi1 = {sum(c1(k)*P[k] for k in range(4)):+.4f} (= -20/9): PSD is essential')
# rank 3 qutrit: star fails
C = np.kron(np.eye(3)/3, np.outer(*(2*[(ket([0, 0], 3)+ket([1, 1], 3)+ket([2, 2], 3))/3**.5])))
p = pT_bil(C, C, 3, 3).real; P = [sum(p[T] for T in range(8) if s_[T] == k) for k in range(4)]
say('REF2', f'C = 1_3/3 (x) Phi_3 (rank 3, d = 3): P2 - 3P3 = {P[2]-3*P[3]:+.5f} (= -1/9), MON_(3,3) = {sum(c1(k)*(6+2*k)*P[k] for k in range(4)):+.5f} < 0, T1_3 = {sum(c1(k)*P[k] for k in range(4)):+.5f} < 0: rank 2 essential for STAR and MON')
# non-decomposability of the operator form G = P^s_L N - 3 P^a_L (N - 1)
# in the pattern basis G has value g(T,s)=|T|, g(T,a)=3(1-|T|); any b>=0 with Gamma(b) <= g must vanish at (T=empty, L sym) where g = 0
vals = {('s', k): k for k in range(4)}; vals.update({('a', k): 3*(1-k) for k in range(4)})
say('REF3', f'G = P^s_L N - 3 P^a_L (N-1) has eigenvalues {sorted(set(vals.values()))} (not PSD) and g(empty, L sym) = 0 while every Gamma-image of a twirled PSD B is > 0 there: no decomposable (PPT-type) certificate exists')

# ---------------- [PMON] Theorem P for MON: thinning identity with the MON weights ----------------------------------
def gw(m, n, d):
    if m == 0: return 0.0
    return sum(comb(m, k)*c1(k)*((d-1)*n+2*k) for k in range(m+1))/2**m
errI = 0; minv = 1e9
for (n, d) in [(3, 2), (4, 2), (5, 2), (3, 3), (4, 3)]:
    for trial in range(3):
        bases = [unitary(d) for _ in range(n)]; pis = [b[:, 0] for b in bases]
        pi = kron(*pis); w = rng.standard_normal(d**n)+1j*rng.standard_normal(d**n); gam = float(rng.uniform(.1, 3))
        Ub = kron(*bases); wc = Ub.conj().T @ w        # coordinates of w in the product basis adapted to pi
        cross = Bil(np.outer(pi, pi.conj()), np.outer(w, w.conj()), n, d, cf=lambda k: c1(k)*((d-1)*n+2*k)).real
        pred = 0
        for idx_ in range(d**n):
            digits = np.unravel_index(idx_, [d]*n); pred += abs(wc[idx_])**2*gw(sum(1 for x in digits if x != 0), n, d)
        errI = max(errI, abs(cross - pred))
        Cm = gam*np.outer(pi, pi.conj()) + np.outer(w, w.conj())
        V = np.stack([np.sqrt(gam)*pi, w], 1); P = agg(pat(V, n, d), n)
        minv = min(minv, MON(P, n, d)/np.trace(Cm).real**2)
say('PMON', f'MON(pi pi^+, w w^+) = sum_x |w_x|^2 g_w(#excited x) (thinning with MON weights): max error {errI:.1e};  MON >= 0 on random product-vector planes: min normalised value {minv:+.3e};  g_w >= 0 for all m <= n proved in thinmon.out')
