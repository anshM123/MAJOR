"""agentSTAR helpers. State: Psi[l,a,c] (L=2, B=3, C=r). sigma = rho_LB = sum_c w_c w_c^dag."""
import numpy as np
sy = np.array([[0, -1j], [1j, 0]]); J = np.kron(sy, sy)
PL = [(0, 1), (0, 2), (1, 2)]
def rand_psi(r, rng, d=3):
    P = rng.standard_normal((2, d, r)) + 1j*rng.standard_normal((2, d, r)); return P/np.linalg.norm(P)
def sigma(P): d = P.shape[1]; G = P.reshape(2*d, -1); return G @ G.conj().T
def psi_of_sigma(s, d=3, tol=1e-13):
    w, U = np.linalg.eigh((s + s.conj().T)/2); k = w > tol
    G = U[:, k]*np.sqrt(w[k]); return G.reshape(2, d, -1)
def tau(P, pl):   # symmetric r x r matrix of plane pl
    W = P[:, list(pl), :].reshape(4, -1); return W.T @ J @ W
def lam(P, pl):
    return np.linalg.svd(tau(P, pl), compute_uv=False)
def conc(P, pl):
    l = np.zeros(4); s = lam(P, pl)[:4]; l[:len(s)] = s
    return max(0.0, l[0]-l[1]-l[2]-l[3])
def lhs(P): return sum(conc(P, p)**2 for p in PL)
def rhoL(P): return np.einsum('lac,mac->lm', P, P.conj())
def Tval(P): return 4*np.real(np.linalg.det(rhoL(P)))
def Mof(P, e):  # steered unnormalised L-state for B-vector e:  sum_a conj(e_a) Psi[:,a,:]
    X = np.einsum('a,lac->lc', e.conj(), P); return X @ X.conj().T
def bl(M): return np.real(np.trace(M)), np.array([2*M[0, 1].real, -2*M[0, 1].imag, (M[0, 0]-M[1, 1]).real])
def V2e(P, e):
    e = e/np.linalg.norm(e); M1 = Mof(P, e); M = rhoL(P); M2 = M - M1
    (p1, s1), (p2, s2) = bl(M1), bl(M2)
    return np.sum((p2*s1 - p1*s2)**2)/(p1*p2*(p1+p2))
def V2(P, rng, starts=6):
    from scipy.optimize import minimize
    f = lambda x: -V2e(P, x[:3] + 1j*x[3:])
    best = None
    for s in range(starts):
        o = minimize(f, rng.standard_normal(6), method='BFGS')
        if best is None or o.fun < best.fun: best = o
    e = best.x[:3] + 1j*best.x[3:]; return -best.fun, e/np.linalg.norm(e)
def C4(r):
    """Wootters concurrence of unnormalised 4x4 PSD (order L,B')."""
    w, U = np.linalg.eigh((r + r.conj().T)/2); W = U*np.sqrt(np.clip(w, 0, None))
    s = np.linalg.svd(W.T @ J @ W, compute_uv=False); l = np.zeros(4); l[:min(4, len(s))] = s[:4]
    return max(0.0, l[0]-l[1]-l[2]-l[3])
def compF(s, F):
    """compress sigma (6x6, order L,B) to subspace spanned by orthonormal columns of F (3x2) -> 4x4"""
    K = np.kron(np.eye(2), F); return K.conj().T @ s @ K
def OVsub(P, e):
    """C(sigma_F)^2/p_F + V2(e), F = e^perp  (a valid lower bound of V via branching + OV)"""
    e = e/np.linalg.norm(e); Q, _ = np.linalg.qr(np.column_stack([e, np.eye(3)]))
    F = Q[:, 1:3]; s = sigma(P); sF = compF(s, F); pF = np.real(np.trace(sF))
    return C4(sF)**2/pF + V2e(P, e)
