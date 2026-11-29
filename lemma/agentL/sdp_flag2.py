"""Memory-efficient flagged SDP (same conditions as sdp_flag.py), built with sparse linear maps.
x = [lam (T), coefficient vectors c_{ab} (a<=b, 24 each)]."""
import numpy as np, scipy.sparse as sp, cvxpy as cp, sys, time, warnings
warnings.filterwarnings('ignore')
from sdp import Problem, INV
from sdp_sum import rho_coef

def build(P, G):
    d = P.d; T = len(G)
    pairs = [(a, b) for a in range(T) for b in range(a, T)]
    pidx = {p: T + 24*k for k, p in enumerate(pairs)}
    nx = T + 24*len(pairs)
    def cidx(a, b, k):  # index in x of coefficient k of Qh[a][b]
        if a <= b: return pidx[a, b] + k
        return pidx[b, a] + INV[k]
    return T, nx, cidx

def solve(P, alpha, G, eps=1e-7, verbose=False, ret=False):
    d = P.d; T, nx, cidx = build(P, G)
    x = cp.Variable(nx)
    cons = [x[:T] >= 0]
    rI = np.array([rho_coef(d, *g)[0] for g in G]); rF = np.array([rho_coef(d, *g)[1] for g in G])
    cons += [rI @ x[:T] == 1, rF @ x[:T] == alpha]
    # diagonal-block symmetry
    for a in range(T):
        for k in range(24):
            if INV[k] > k: cons.append(x[cidx(a, a, k)] == x[cidx(a, a, INV[k])])
    # anchoring: lam_a Jeq_a = sum_b Eq @ c_ab
    Eq = P.Eq; m = Eq.shape[0]
    for a in range(T):
        rows, cols, vals = [], [], []
        Ja = P.Jeq(*G[a])
        A = sp.lil_matrix((m, nx))
        A[:, a] = Ja.reshape(-1, 1)
        for b in range(T):
            for k in range(24):
                A[:, cidx(a, b, k)] = A[:, cidx(a, b, k)] - Eq[:, k].reshape(-1, 1)
        cons.append(sp.csr_matrix(A) @ x == 0)
    Jbl = [P.Jblocks(*g) for g in G]
    def lmi(blockfun, n):
        # returns sparse map x -> vec(M) for the (n*T)x(n*T) block matrix
        N = n*T; rows, cols, vals = [], [], []
        for (r, c, xi, val) in blockfun():
            rows.append(r); cols.append(xi); vals.append(val)
        A = sp.csr_matrix((vals, (rows, cols)), shape=(N*N, nx))
        Mx = cp.reshape(A @ x, (N, N), order='C')
        return (Mx + Mx.T)/2
    for bi, Bb in enumerate(P.B1):
        n = Bb.shape[1]; N = n*T
        for sgn in (+1, -1):
            def bf(sgn=sgn, Bb=Bb, bi=bi, n=n):
                for a in range(T):
                    for b in range(T):
                        for i in range(n):
                            for j in range(n):
                                r = (a*n+i)*N + (b*n+j)
                                if a == b and Jbl[a][bi][i, j] != 0:
                                    yield (r, None, a, Jbl[a][bi][i, j])
                                for k in range(24):
                                    if Bb[k, i, j] != 0:
                                        yield (r, None, cidx(a, b, k), sgn*Bb[k, i, j])
            M = lmi(lambda: ((r, None, xi, v) for (r, _, xi, v) in bf()), n)
            cons.append(M >> 0)
    for Bb in P.B2:
        n = Bb.shape[1]; N = n*T
        def bf2(Bb=Bb, n=n):
            for a in range(T):      # block row s=a, col t=b holds Qh[b][a]^Gamma
                for b in range(T):
                    for i in range(n):
                        for j in range(n):
                            r = (a*n+i)*N + (b*n+j)
                            for k in range(24):
                                if Bb[k, i, j] != 0:
                                    yield (r, None, cidx(b, a, k), Bb[k, i, j])
        cons.append(lmi(bf2, n) >> 0)
    pr = cp.Problem(cp.Minimize(0), cons)
    pr.solve(solver='SCS', eps=eps, max_iters=50000, verbose=verbose)
    lam = None if x.value is None else x.value[:T]
    if ret: return pr.status, lam, x.value
    return pr.status, lam

if __name__ == '__main__':
    import g01_flag as g
    d = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    P = Problem(d); nb = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    G = g.flags(d, nb, nb)
    for al in [float(v) for v in sys.argv[1].split(',')]:
        t0 = time.time(); st, lam = solve(P, al, G)
        sup = None if lam is None else [(tuple(np.round(G[i], 3)), round(lam[i], 4)) for i in range(len(G)) if lam[i] > 1e-4]
        print("FLAG2 d=%d T=%d alpha=%.4f %s (%.0fs) support=%s" % (d, len(G), al, st, time.time()-t0, sup), flush=True)
