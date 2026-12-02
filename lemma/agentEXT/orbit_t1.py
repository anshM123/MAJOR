"""Local-SLOCC orbit test for T1: for a fixed rank-2 PSD C, minimise N(gCg^dag) = Phi1/(Tr)^2 over g in GL(d)^n.
Report: the orbit infimum, whether it is reached at an interior point (|g| bounded, cond(g) bounded) or at the
boundary (some g_j degenerates), and the class of the limit configuration.
usage: orbit_t1.py n d nC seed"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
n, d, nC, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
D = d ** n; om = om_c1(n); rng = np.random.default_rng(seed)
def Nval(X):          # X (2, D) unnormalised columns; C = sum x x^dag
    K = cross_tensor(X, n, d); W = contract(K, om)
    phi = W[0, 0, 0, 0].real + W[1, 1, 1, 1].real + 2 * W[0, 1, 0, 1].real
    tr = (X.abs() ** 2).sum()
    return phi / tr ** 2
def act(gs, X):
    Y = X.reshape((2,) + (d,) * n)
    for j, g in enumerate(gs):
        Y = torch.movedim(torch.tensordot(g, Y, dims=([1], [1 + j])), 0, 1 + j)
    return Y.reshape(2, D)
def unpackg(p):
    p = p.reshape(n, 2, d, d); return [torch.complex(p[j, 0], p[j, 1]) for j in range(n)]
for c in range(nC):
    X0 = torch.tensor(rng.standard_normal((2, D)) + 1j * rng.standard_normal((2, D)))
    N0 = Nval(X0).item()
    def fg(p):
        pt = torch.tensor(p, requires_grad=True); gs = unpackg(pt)
        v = Nval(act(gs, X0)); g, = torch.autograd.grad(v, pt); return v.item(), g.numpy().copy()
    best = None
    for s in range(6):
        p0 = np.concatenate([np.stack([np.eye(d) + 0.3 * rng.standard_normal((d, d)), 0.3 * rng.standard_normal((d, d))]).reshape(-1) for j in range(n)])
        res = minimize(fg, p0, jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-15, 'gtol': 1e-12})
        if best is None or res.fun < best.fun: best = res
    gs = unpackg(torch.tensor(best.x))
    conds = [np.linalg.cond(g.numpy()) for g in gs]
    Y = act(gs, X0).detach(); Y = Y / torch.sqrt((Y.abs() ** 2).sum())
    Q, R = torch.linalg.qr(Y.T); U = Q.T
    eps, _ = eps_plane(U, n, d); sp = spectator_profile(U, n, d)
    big = max([popc(B) for B, v in sp.items() if v < 1e-4], default=0)
    ev = torch.linalg.svdvals(Y) ** 2
    print(f'C{c}: N(C)={N0:.4f}  orbit inf N={best.fun:.3e}  cond(g_j)={["%.1e" % x for x in conds]}  eig={ev[0]:.3f},{ev[1]:.2e} eps(limit plane)={eps:.1e} spect={big}', flush=True)
