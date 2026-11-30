"""Search for admissible block subspaces S (condition (i)) by minimising f(S) = ||Pi1 W Pi2||_F^2,
Pi1 = (C -> P C P), Pi2 = (C -> P C (1-P)), W = endpoint superoperator on m qutrits (explicit matrix).
Then classify minimisers: local marginal ranks, connected LU stabiliser, weight-space test.
usage: python3 adm_search.py m k nstarts [seed]
"""
import sys, numpy as np, itertools
from scipy.optimize import minimize
from d2lib import Wmap, orth, complement, admissibility

def W_matrix(dims):
    D = int(np.prod(dims))
    W = np.zeros((D * D, D * D))
    for a in range(D * D):
        E = np.zeros(D * D); E[a] = 1
        W[:, a] = Wmap(E.reshape(D, D).astype(complex), dims).real.reshape(-1)
    return W

def make_f(W, D, k):
    I = np.eye(D)
    def unpack(x):
        return (x[:D * k] + 1j * x[D * k:]).reshape(D, k)
    def fg(x):
        B = unpack(x)
        G = B.conj().T @ B
        Gi = np.linalg.inv(G)
        P = B @ Gi @ B.conj().T
        Pi1 = np.kron(P, P.T)
        Pi2 = np.kron(P, (I - P).T)
        M = Pi1 @ W @ Pi2
        f = np.real(np.vdot(M, M))
        G1 = (W @ Pi2 @ W).reshape(D, D, D, D)
        G2 = (W @ Pi1 @ W).reshape(D, D, D, D)
        def gA(A, Gt):   # Tr[kron(dP, A) G] = Tr[dP Gam]
            return np.einsum('kl,jlik->ji', A, Gt)
        def gB(A, Gt):   # Tr[kron(A, dP^T) G] = Tr[dP Gam]
            return np.einsum('ij,jlik->kl', A, Gt)
        Gam = gA(P.T, G1) + gB(P, G1) + gA((I - P).T, G2) - gB(P, G2)
        Gh = (Gam + Gam.conj().T) / 2
        g = 2 * (I - P) @ Gh @ B @ Gi
        return f, np.concatenate([g.real.reshape(-1), g.imag.reshape(-1)])
    return fg, unpack

def local_marginal_ranks(B, dims, tol=1e-6):
    m = len(dims); D = B.shape[0]
    P = B @ B.conj().T
    out = []
    for s in range(m):
        T = P.reshape(list(dims) + list(dims))
        others = [i for i in range(m) if i != s]
        T = np.transpose(T, [s] + others + [m + s] + [m + i for i in others]).reshape(dims[s], D // dims[s], dims[s], D // dims[s])
        rho = np.einsum('aibi->ab', T)
        ev = np.linalg.eigvalsh(rho)
        out.append(int(np.sum(ev > tol * ev.max())))
    return out

def local_generators(dims):
    """Hermitian basis of sum_s u(d_s) acting on H (traceless parts + one identity)."""
    gens = []
    m = len(dims)
    for s in range(m):
        d = dims[s]
        for a in range(d):
            for c in range(d):
                X = np.zeros((d, d), complex)
                if a == c:
                    if a == d - 1: continue
                    X[a, a] = 1; X[d - 1, d - 1] = -1
                elif a < c:
                    X[a, c] = X[c, a] = 1
                else:
                    X[a, c] = 1j; X[c, a] = -1j
                ops = [np.eye(dd) for dd in dims]; ops[s] = X
                full = ops[0]
                for o in ops[1:]: full = np.kron(full, o)
                gens.append(full)
    return gens

def stabiliser_test(B, dims, tol=1e-7):
    """Connected local-unitary stabiliser: Lie algebra g = {X in span(gens): [X, P] = 0}.
    Returns dim g, whether g acts by scalars on S, and dim of the joint weight space containing S."""
    P = B @ B.conj().T
    gens = local_generators(dims)
    A = np.array([(X @ P - P @ X).reshape(-1) for X in gens]).T
    A = np.concatenate([A.real, A.imag])
    u, s, vt = np.linalg.svd(A)
    null = vt[np.sum(s > tol):].T if A.shape[1] > np.sum(s > tol) else np.zeros((len(gens), 0))
    g = [sum(c * X for c, X in zip(null[:, i], gens)) for i in range(null.shape[1])]
    # subalgebra h of g acting by scalars on S
    if g:
        k = B.shape[1]
        cons = []
        for X in g:
            XS = B.conj().T @ X @ B
            XS = XS - np.trace(XS) / k * np.eye(k)
            cons.append(np.concatenate([XS.real.reshape(-1), XS.imag.reshape(-1)]))
        cons = np.array(cons).T
        u2, s2, vt2 = np.linalg.svd(cons)
        r2 = int(np.sum(s2 > 1e-6))
        hn = vt2[r2:].T
        g = [sum(c * X for c, X in zip(hn[:, i], g)) for i in range(hn.shape[1])]
    scal = True; rows = []
    for X in g:
        XS = B.conj().T @ X @ B
        lam = np.trace(XS) / B.shape[1]
        if np.linalg.norm(XS - lam * np.eye(B.shape[1])) > 1e-6:
            scal = False
        rows.append(X - lam * np.eye(P.shape[0]))
    if rows:
        Mst = np.concatenate(rows)
        sv = np.linalg.svd(Mst, compute_uv=False)
        wdim = int(np.sum(sv < 1e-6)) + (P.shape[0] - len(sv) if len(sv) < P.shape[0] else 0)
    else:
        wdim = P.shape[0]
    return len(g), scal, wdim

if __name__ == '__main__':
    m, k, nst = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
    dims = (3,) * m; D = 3 ** m
    W = W_matrix(dims)
    fg, unpack = make_f(W, D, k)
    rng = np.random.default_rng(seed)
    # gradient check
    x0 = rng.standard_normal(2 * D * k)
    f0, g0 = fg(x0); dx = rng.standard_normal(2 * D * k) * 1e-6
    print('grad check', (fg(x0 + dx)[0] - fg(x0 - dx)[0]) / 2, g0 @ dx)
    for st in range(nst):
        x0 = rng.standard_normal(2 * D * k)
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12, 'ftol': 1e-16})
        B = orth(unpack(res.x))
        fval = admissibility(B, dims)
        lr = local_marginal_ranks(B, dims)
        ng, scal, wdim = stabiliser_test(B, dims)
        np.save('adm_m%d_k%d_s%d_%d.npy' % (m, k, seed, st), B)
        print('m=%d k=%d start %2d: ||(i)|| = %.2e  marg ranks %s  stab dim %d  scalar %s  weight-space dim %d'
              % (m, k, st, fval, lr, ng, scal, wdim), flush=True)
