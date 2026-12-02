"""Numerical checks of every PROVED statement in PROOF.md (agent G3Q).  Run: python3 -I checks.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
from scipy.optimize import minimize
import lib, pauli
from lib import SUBS, g, Pmats, rand_frame, kron
rng = np.random.default_rng(2024)
sy = np.array([[0, -1j], [1j, 0]])

# ---------- [R1] Pauli / Bell-pattern form ----------
err = 0
for _ in range(5):
    U, V = rand_frame(rng); T = pauli.Tmat(U, V); sv = pauli.sector_vals(T); ga = lib.gall(U, V)
    err = max(err, max(abs(sv[S] - ga[S]) for S in SUBS))
    # rank 4, Takagi values 8
    s = np.linalg.svd(T, compute_uv=False); err = max(err, abs(s[:4] - 8).max(), s[4])
print(f'[R1] g(P_S) = 2^(|S|-3)(||T_S||_1 - 2||T_S||), T rank 4 with values 8: max err {err:.1e}')

# ---------- [R2] reduction-map formula ----------
def psi_of(U):      # psi = sum_k u_k (x) |k>_L  as 16-vector, index (h, k)
    return (U.T).reshape(-1)
def marg(rho, keep):   # rho on (s0,s1,s2,L) qubits; keep list of qubit indices
    r = rho.reshape([2]*8); n = 4
    tr = [q for q in range(4) if q not in keep]
    letters = 'abcdefgh'; A = list('abcd'); Bq = list('efgh')
    for q in tr: Bq[q] = A[q]
    out = ''.join(A[q] for q in keep) + ''.join(Bq[q] for q in keep)
    m = np.einsum(''.join(A) + ''.join(Bq) + '->' + out, r)
    d = 2**len(keep); return m.reshape(d, d)
def red_S(sig, S):     # (R^{(x)S} (x) id_L)(sigma_{SL}), R(X) = Tr(X) I - X
    keep = list(S) + [3]; out = 0
    for r in range(len(S) + 1):
        for K in itertools.combinations(S, r):
            m = marg(sig, list(K) + [3])     # sigma_{KL}
            # embed m (on K,L) into (S,L) with identity on S\K
            full = np.kron(m, np.eye(2**(len(S) - len(K))))
            order = list(K) + [3] + [j for j in S if j not in K]     # current qubit order
            perm = [order.index(q) for q in keep]
            k = len(keep); full = full.reshape([2]*(2*k)).transpose(perm + [p + k for p in perm]).reshape(2**k, 2**k)
            out = out + (-1)**len(K) * full
    return out
err = 0
for _ in range(3):
    U, V = rand_frame(rng); P = Pmats(U, V); rho = np.outer(psi_of(U), psi_of(U).conj()); sig = np.outer(psi_of(V), psi_of(V).conj())
    for S in SUBS:
        R = red_S(sig, S)
        for __ in range(3):
            M = rng.standard_normal((2, 2)) + 1j*rng.standard_normal((2, 2)); M /= np.sqrt(abs(np.linalg.det(M)))
            lhs = np.real(M.reshape(-1).conj() @ (P[S].reshape(2,2,2,2).transpose(0,3,2,1).reshape(4,4)) @ M.reshape(-1))
            A = M.T; Wf = np.kron(np.eye(8), A); rA = Wf @ rho @ Wf.conj().T
            rhs = np.real(np.trace(marg(rA, list(S) + [3]) @ R))
            err = max(err, abs(lhs - rhs))
print(f'[R2] <M|P_S^Gamma|M> = Tr[rho^(M^T)_SL (R^S (x) id)(sigma_SL)]: max err {err:.1e}')

# ---------- [P1] (empty,123) pair ----------
worst = 9
for _ in range(2000):
    U, V = rand_frame(rng); P = Pmats(U, V); worst = min(worst, g(P[()]) + g(P[(0,1,2)]))
    E = kron(1j*sy, 1j*sy, 1j*sy).real; N = U @ E @ V.T
    assert abs(-2*abs(np.linalg.det(N)) - g(P[(0,1,2)])) < 1e-6
print(f'[P1] g(P_0)+g(P_123) >= 0 and g(P_123) = -2|det(U^T eps^3 V)|: min over 2000 random {worst:.3e}')

# ---------- [P2] mixed-state extension ----------
def P_mixed(rho, sig):
    """P_S[(k,l),(k',l')] = Tr[L_S (rho_{k'k} (x) sig_{l'l})], rho on H (x) L (index (h,k))."""
    r = rho.reshape(8, 2, 8, 2); s_ = sig.reshape(8, 2, 8, 2); out = {}
    for S in SUBS:
        L = lib.LS[S].reshape(8, 8, 8, 8)    # [hu', hv', hu, hv]
        # Tr[L (rho_{k'k} (x) sig_{l'l})] = sum L[a',b',a,b] rho[a,k',a',k] sig[b,l',b',l]
        out[S] = np.einsum('ABab,aKAk,bLBl->klKL', L, r, s_).reshape(4, 4)
    return out
U, V = rand_frame(rng); rho = np.outer(psi_of(U), psi_of(U).conj()); sig = np.outer(psi_of(V), psi_of(V).conj())
Pm = P_mixed(rho, sig); P = Pmats(U, V); err = max(np.abs(Pm[S] - P[S]).max() for S in SUBS)
def G3mixed(x):
    z = x[:32] + 1j*x[32:64]; w = x[64:96] + 1j*x[96:128]
    a = z.reshape(2, 16); b = w.reshape(2, 16)
    rho = a.T @ a.conj(); sig = b.T @ b.conj()        # rank-2 mixed states on H (x) L
    Pm = P_mixed(rho, sig); return sum(g(Pm[S]) for S in SUBS), rho
best = 9
for st in range(3):
    r = minimize(lambda x: G3mixed(x)[0] / max(np.linalg.norm(x[:64])*np.linalg.norm(x[64:]), 1e-9)**2, rng.standard_normal(128), method='Nelder-Mead' if False else 'L-BFGS-B', options={'maxiter': 150})
    best = min(best, r.fun)
print(f'[P2] mixed P_S reproduces pure P_S (err {err:.1e}); min G3 over rank-2 mixed (rho,sigma), 3 local searches: {best:.3e}')

# ---------- [P4] single-component Lin formula ----------
from linlib import basis, F as Flin, subsets
import torch
B3 = basis(3)
Ee = np.array([[0, 1], [-1, 0.]])
def lin_from_parts(E1, Psi23):
    # Psi = E1 (site 0, as 4-leg tensor [u1,u2,v1,v2]) (x) Psi23 (sites 1,2, as [u1,u2,v1,v2] with u = 4-dim)
    T = np.einsum('ab,cd,ijkl->aibjckdl', E1, E1, Psi23).reshape(8, 8, 8, 8)   # [hu1, hu2, hv1, hv2]
    return T.transpose(0, 2, 1, 3).reshape(64, 64)
err = 0
for _ in range(3):
    Y = rng.standard_normal((4,4,4,4)) + 1j*rng.standard_normal((4,4,4,4))
    Y = Y + Y.transpose(1,0,2,3); Y = Y + Y.transpose(0,1,3,2)      # Sym2(H23_u) (x) Sym2(H23_v)
    # restrict to Sym2 per site, i.e. symmetric under swapping copies site-wise
    Y6 = Y.reshape(2,2,2,2,2,2,2,2)   # [u1a,u1b,u2a,u2b,v1a,v1b,v2a,v2b]
    for (p, q) in [((0,), (2,)), ((1,), (3,)), ((4,), (6,)), ((5,), (7,))]:
        perm = list(range(8)); perm[p[0]], perm[q[0]] = perm[q[0]], perm[p[0]]; Y6 = Y6 + Y6.transpose(perm)
    Y = Y6.reshape(4,4,4,4)
    Psi = torch.tensor(lin_from_parts(Ee, Y), dtype=torch.complex128)
    val = Flin(Psi, B3, 3).item()
    Psi23 = torch.tensor(Y.transpose(0,2,1,3).reshape(16,16), dtype=torch.complex128); B2 = basis(2); pred = 0
    # Psi23 as a form on (sites 1,2) two-copy space; sectors S' of {1,2}
    for S in subsets(2):
        sv = torch.linalg.svdvals(B2[S].T @ Psi23 @ B2[S]).numpy(); pred += 2**len(S)*6*(sv.sum() - sv[0])
    err = max(err, abs(val - pred)/max(1, abs(pred)))
print(f'[P4] single-component formula F = 6 sum 2^|S\'| (||Psi\'||_1 - ||Psi\'||): rel err {err:.1e}')
