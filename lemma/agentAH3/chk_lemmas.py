"""Numerical verification of the PROVED lemmas and the exact families (agentAH3).
run: python3 -I chk_lemmas.py
"""
import sys, os, itertools
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from core import *
from patt import pats

rng = np.random.default_rng(2026)
eps = np.array([[0., 1.], [-1., 0.]])

def unit(x): return x / np.linalg.norm(x)

def prod(*vs):
    out = vs[0]
    for v in vs[1:]: out = np.kron(out, v)
    return out

# ---------------- Lemma A: t-decomposition ----------------
def lemmaA():
    worst = 0; signs = set()
    for n in (3, 4):
        d = 2
        for _ in range(50):
            X = [rc(rng, (d,)*n) for _ in range(2)]; Y = [rc(rng, (d,)*n) for _ in range(2)]
            lam = {S: np.exp(2j*np.pi*rng.random()) for S in subsets(n) if S}
            ell = {S: ell_all([X[0], lam[S]*X[1]], Y)[S] for S in lam}
            s1s2 = np.sqrt(wedge2(*X) * wedge2(*Y))
            Tk = [sum(ell[S] for S in ell if len(S) <= k) + 2*s1s2 for k in range(1, n+1)]
            for t in (0.1, 0.37, 2/3, 0.9):
                F = sum(t**(len(S)-1)*ell[S] for S in ell) + 2*s1s2
                p = [t**(k-1) - t**k for k in range(1, n)] + [t**(n-1)]
                worst = max(worst, abs(F - sum(pk*T for pk, T in zip(p, Tk))))
            if n == 3:
                signs.add(np.sign(ell[(0, 1, 2)]))   # t^2 coefficient of F(t) at n=3
    print(f'[A] max |F(t) - sum_k p_k(t) T_k| = {worst:.2e};  signs of t^2-coefficient seen: {sorted(signs)}')

# ---------------- Lemma B: weight distribution ----------------
def lemmaB():
    from wdist import comps
    worst = 0
    for n, d in [(3, 2), (3, 3), (2, 3), (4, 2)]:
        for _ in range(5):
            X = [rc(rng, (d,)*n) for _ in range(2)]; Y = [rc(rng, (d,)*n) for _ in range(2)]
            C = sum(np.outer(X[k].reshape(-1), Y[k].reshape(-1).conj()) for k in range(2))
            cR = {R: np.sum(abs(v)**2) for R, v in comps(C, n, d).items()}
            ea = ell_all(X, Y)
            worst = max(worst, max(abs(ea[S] - sum((1-d)**len(set(S)-set(R))*cR[R] for R in cR)) / (1+abs(ea[S])) for S in ea))
    print(f'[B] weight-distribution formula, max rel err = {worst:.2e}')

# ---------------- Lemma C: top sector at d=2 ----------------
def lambda2(M):
    m = M.shape[0]; idx = [(i, j) for i in range(m) for j in range(i+1, m)]
    return np.array([[M[i, k]*M[j, l] - M[i, l]*M[j, k] for (k, l) in idx] for (i, j) in idx]), idx

def comp_proj(n, d):
    """orthogonal projectors (in Lambda^2 coordinates) onto pattern components K (odd)"""
    D = d**n
    _, idx = lambda2(np.eye(D))
    # basis vector e_i ^ e_j as tensor (e_i e_j - e_j e_i)/sqrt2
    B = np.zeros((D*D, len(idx)))
    for c, (i, j) in enumerate(idx):
        B[i*D+j, c] = 1/np.sqrt(2); B[j*D+i, c] = -1/np.sqrt(2)
    out = {}
    for K in subsets(n):
        if len(K) % 2 == 0: continue
        # Pi_K on two copies
        P = np.eye(1)
        I = np.eye(d*d); Fs = np.zeros((d*d, d*d))
        for a in range(d):
            for b in range(d): Fs[a*d+b, b*d+a] = 1
        Pa = (I - Fs)/2; Ps = (I + Fs)/2
        ops = [Pa if j in K else Ps for j in range(n)]
        # build Pi_K acting on (site1..siten)(site1'..siten') : order copies as (x)(y)
        T = ops[0]
        for o in ops[1:]: T = np.kron(T, o)       # ordering (s1 s1')(s2 s2')...
        # permute to (s1..sn)(s1'..sn')
        perm_in = []
        sh = [d]*(2*n)
        T = T.reshape(sh + sh)
        order = [2*j for j in range(n)] + [2*j+1 for j in range(n)]
        T = T.transpose(order + [2*n + o for o in order]).reshape(D*D, D*D)
        out[K] = B.T @ T @ B
    return out

def lemmaC():
    worst_ell = 9; worst_id = 0; worst_comp = 9
    for n in (3, 4):
        d = 2; D = d**n
        E = eps
        for _ in range(n-1): E = np.kron(E, eps)
        L2E, _ = lambda2(E)
        PK = comp_proj(n, d)
        for _ in range(40):
            X = rc(rng, (D, 2)); Y = rc(rng, (D, 2))
            N = X.T @ E @ Y
            for _ in range(3):
                A = rc(rng, (2, 2)); W = A / np.sqrt(np.linalg.det(A))
                XW = X @ W
                ell = ell_all([XW[:, 0].reshape((d,)*n), XW[:, 1].reshape((d,)*n)],
                              [Y[:, 0].reshape((d,)*n), Y[:, 1].reshape((d,)*n)])[tuple(range(n))]
                worst_ell = min(worst_ell, (ell + 2*abs(np.linalg.det(N))) / (1 + abs(ell)))
            wX = np.array([X[i, 0]*X[j, 1] - X[j, 0]*X[i, 1] for i in range(D) for j in range(i+1, D)])
            wY = np.array([Y[i, 0]*Y[j, 1] - Y[j, 0]*Y[i, 1] for i in range(D) for j in range(i+1, D)])
            pis = {K: (P @ wX) @ L2E @ (P @ wY) for K, P in PK.items()}
            worst_id = max(worst_id, abs(np.linalg.det(N) - sum(pis.values())) / (1 + abs(np.linalg.det(N))))
            DX = Dcomp(X[:, 0].reshape((d,)*n), X[:, 1].reshape((d,)*n)); DY = Dcomp(Y[:, 0].reshape((d,)*n), Y[:, 1].reshape((d,)*n))
            for K in pis:
                worst_comp = min(worst_comp, np.sqrt(DX[K]*DY[K]) - abs(pis[K]))
                assert abs(np.linalg.norm(PK[K] @ wX)**2 - DX[K]) < 1e-9 * (1 + DX[K])
    print(f'[C] min (ell_top + 2|det N|)/(1+|ell|) = {worst_ell:.2e} (>=0);  det N = sum_K pi_K err {worst_id:.2e};'
          f'  min (D^K D^K - |pi_K|) = {worst_comp:.2e} (>=0)')

# ---------------- Lemma D: twirl / singleton-pattern Ptolemy ----------------
def mub(d):
    if d == 2:
        s = 1/np.sqrt(2)
        return [np.array([1, 0]), np.array([0, 1]), np.array([s, s]), np.array([s, -s]), np.array([s, 1j*s]), np.array([s, -1j*s])]
    if d == 3:
        w = np.exp(2j*np.pi/3); out = [np.eye(3)[i] for i in range(3)]
        for a in range(3):
            for b in range(3):
                out.append(np.array([1, w**(b), w**(2*b + a)]) / np.sqrt(3) if False else
                           np.array([w**(a*k*k + b*k) for k in range(3)]) / np.sqrt(3))
        return out

def lemmaD():
    worst_tw = 0; worst_pt = 9
    for d in (2, 3):
        M = mub(d); N = len(M)
        # 2-design check: sum |bb><bb| = N/dimSym * P^s
        S = sum(np.outer(np.kron(b, b), np.kron(b, b).conj()) for b in M)
        I = np.eye(d*d); Fs = np.zeros((d*d, d*d))
        for a in range(d):
            for b in range(d): Fs[a*d+b, b*d+a] = 1
        cs = d*(d+1)/2
        assert np.abs(S*cs/N - (I+Fs)/2).max() < 1e-12
        n = 3
        for _ in range(20):
            u0, u1, v0, v1 = [rc(rng, (d,)*n) for _ in range(4)]
            chi, e0, e1, dU, dV = pats(u0, u1, v0, v1)
            for j in range(n):
                # twirl: chi_j = sum_{b,c} w * chi^(1)(compressed)
                others = [k for k in range(n) if k != j]
                tot = 0; tot_e0 = 0
                for b in M:
                    for c in M:
                        def comp(x):
                            y = np.moveaxis(x, j, 0)
                            return np.einsum('abc,b,c->a', y, b.conj(), c.conj())
                        a0, a1, c0, c1 = comp(u0), comp(u1), comp(v0), comp(v1)
                        chi1 = 0.5*(np.vdot(a0, a1)*np.vdot(c1, c0) - np.vdot(a0, c0)*np.vdot(c1, a1))
                        tot += (cs/N)**2 * chi1
                worst_tw = max(worst_tw, abs(tot - chi[(j,)]) / (1 + abs(chi[(j,)])))
                rhs = np.sqrt(max(e0[(j,)].real*e1[(j,)].real, 0)) + np.sqrt(max(dU[(j,)].real*dV[(j,)].real, 0))
                worst_pt = min(worst_pt, rhs - abs(chi[(j,)]))
    print(f'[D] twirl identity chi_j = avg of 1-site chi: max rel err {worst_tw:.2e};  min singleton-Ptolemy slack {worst_pt:.2e} (>=0)')

# ---------------- exact families ----------------
def families():
    e = np.eye(2); phi = (prod(e[0], e[1]) - prod(e[1], e[0])) / np.sqrt(2)   # singlet on BC, <phi,00>=0
    b = prod(e[0], e[0])
    # (F1) Bell-spectator family: u_k=|k>phi, v_k=|k>b
    u0, u1, v0, v1 = [x.reshape(2, 2, 2) for x in (np.kron(e[0], phi), np.kron(e[1], phi), np.kron(e[0], b), np.kron(e[1], b))]
    zeta, E0, E1 = frame_quantities(u0, u1, v0, v1)
    DU = Dcomp(u0, u1); DV = Dcomp(v0, v1)
    DK = sum(np.sqrt(DU[K]*DV[K]) for K in DU)
    print('[F1] Bell-spectator: |zeta|=', {S: round(abs(z), 12) for S, z in zeta.items()},
          ' (D^K_U)^2=', {K: round(v, 12) for K, v in DU.items()}, ' sum_K D^K D^K =', round(DK, 12), '(sqrt3/2 =', round(np.sqrt(3)/2, 12), ')')
    for t in (2/3, np.sqrt(3)/2, 0.9, 1.0):
        lhs, en, DD, _, _ = ah_terms(u0, u1, v0, v1, wt(3, t))
        print(f'      t={t:.4f}: sum|z| = {lhs:.12f} (t+t^2={t+t*t:.12f}), sqrt(e0e1)={en:.12f} (t), '
              f'AH ratio (DD) {lhs/(t*DD+en):.6f}, AH ratio (DK) {lhs/(t*DK+en):.6f}')
    # (F2) single-site sharpened P1 fails: u_k=v_k=|k>Phi+
    Phi = (prod(e[0], e[0]) + prod(e[1], e[1])) / np.sqrt(2)
    u0, u1 = np.kron(e[0], Phi).reshape(2, 2, 2), np.kron(e[1], Phi).reshape(2, 2, 2)
    zeta, E0, E1 = frame_quantities(u0, u1, u0, u1)
    DU = Dcomp(u0, u1)
    dA = abs(zeta[(0,)]) - np.sqrt(E0[(0,)]*E1[(0,)])
    print(f'[F2] u=v=|k>Phi+: delta_A = {dA:.12f}, D^A D^A = {DU[(0,)]:.12f}, ratio {dA/DU[(0,)]:.12f} (4/3);'
          f' delta_B = {abs(zeta[(1,)]) - np.sqrt(E0[(1,)]*E1[(1,)]):.12f}, delta_C = {abs(zeta[(2,)]) - np.sqrt(E0[(2,)]*E1[(2,)]):.12f},'
          f' (D^ABC)^2 = {DU[(0,1,2)]:.12f}')
    s = sum(abs(zeta[(j,)]) - np.sqrt(E0[(j,)]*E1[(j,)]) for j in range(3))
    print(f'      FO sum delta_j = {s:.2e};  sum_j D^jD^j - 3 D^ABC D^ABC = {sum(DU[(j,)] for j in range(3)) - 3*DU[(0,1,2)]:.2e}  (tight at c=-3)')
    # (F3) |000>,|111> : FO tight at c=-3
    u0, u1 = prod(e[0], e[0], e[0]).reshape(2, 2, 2), prod(e[1], e[1], e[1]).reshape(2, 2, 2)
    zeta, E0, E1 = frame_quantities(u0, u1, u0, u1); DU = Dcomp(u0, u1)
    print(f'[F3] u=v=(|000>,|111>): delta_j = {[round(abs(zeta[(j,)]) - np.sqrt(E0[(j,)]*E1[(j,)]), 12) for j in range(3)]},'
          f' (D^K)^2 = {[round(v, 12) for v in DU.values()]}  -> sum_j D^jD^j + c D^ABC D^ABC = (3+c)/4 >= 0 iff c >= -3')
    # d=3 Bell-spectator threshold
    e3 = np.eye(3); phi3 = sum(np.kron(e3[i], e3[(i+1) % 3]) for i in range(3)) / np.sqrt(3); b3 = np.kron(e3[0], e3[0])
    u0, u1, v0, v1 = [x.reshape(3, 3, 3) for x in (np.kron(e3[0], phi3), np.kron(e3[1], phi3), np.kron(e3[0], b3), np.kron(e3[1], b3))]
    DU = Dcomp(u0, u1); DV = Dcomp(v0, v1); DK = sum(np.sqrt(max(DU[K]*DV[K], 0)) for K in DU)
    for t in (2/3, 0.887, 0.9, 1.0):
        lhs, en, DD, _, _ = ah_terms(u0, u1, v0, v1, wt(3, t))
        print(f'[F1,d=3] t={t:.3f}: AH ratio (DD) {lhs/(t*DD+en):.6f}, AH ratio (DK) {lhs/(t*DK+en):.6f}')

if __name__ == '__main__':
    lemmaA(); lemmaB(); lemmaC(); lemmaD(); families()
