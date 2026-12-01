"""GHZ-type family C = sum_kl M_kl |u_k^{(x)n}><v_l^{(x)n}|.  q_m = M^dag G^{o m} M, |.|^2 = M^dag B^{o m} M (Hadamard powers),
G_{(kl),(k'l')} = <u_k|u_k'><v_l'|v_l> - s conj(<v_l|u_k>)<v_l'|u_k'>.  Pieces at any site = all N (2x2) on the same family with m=n-1.
GSCI ratio (best M) = lam_min(G^n,B^n) / ((1-s) lam_min(G^{n-1},B^{n-1})).  Search over u,v in C^3 (and C^2)."""
import sys, numpy as np
from scipy.optimize import minimize
from scipy.linalg import eigh
s = 0.4
def GB(P, d):
    V = (P[:4 * d] + 1j * P[4 * d:]).reshape(4, d); V = V / np.linalg.norm(V, axis=1, keepdims=True)
    u, v = V[:2], V[2:]
    uu = u.conj() @ u.T; vv = v.conj() @ v.T; vu = v.conj() @ u.T  # uu[k,k']=<u_k|u_k'>, vv[l,l']=<v_l|v_l'>, vu[l,k]=<v_l|u_k>
    B = np.einsum('ab,dc->acbd', uu, vv).reshape(4, 4)  # (k,l),(k',l'): <u_k|u_k'><v_l'|v_l>
    A = np.einsum('ca,db->acbd', vu.conj(), vu).reshape(4, 4)  # conj(<v_l|u_k>) <v_l'|u_k'>
    return B - s * A, B
def lmin(G, B, m):
    Gm, Bm = G ** m, B ** m
    ev, U = np.linalg.eigh(Bm); keep = ev > 1e-10 * ev.max()
    W = U[:, keep] / np.sqrt(ev[keep]); return np.linalg.eigvalsh(W.conj().T @ Gm @ W)[0]
def mu(n): return (1 - 2 * s) * (1 - s) ** (n - 1)
def ratio(P, n, d):
    G, B = GB(P, d); return lmin(G, B, n) / ((1 - s) * lmin(G, B, n - 1))
rng = np.random.default_rng(0)
for d in (2, 3):
    for n in [3, 4, 5, 6, 7, 8, 10, 12, 16, 20]:
        best = (np.inf, None)
        for st in range(60):
            P0 = rng.standard_normal(8 * d)
            try:
                r = minimize(ratio, P0, args=(n, d), method='Nelder-Mead', options={'maxiter': 4000, 'xatol': 1e-10, 'fatol': 1e-12})
                r = minimize(ratio, r.x, args=(n, d), method='BFGS')
            except Exception: continue
            if r.fun < best[0]: best = (r.fun, r.x)
        G, B = GB(best[1], d)
        print(f'd={d} n={n:2d} worst GSCI ratio in GHZ family = {best[0]:.6f}   R_n/mu_n={lmin(G, B, n) / mu(n):.4f}  g/mu_(n-1)={lmin(G, B, n - 1) / mu(n - 1):.4f}', flush=True)
