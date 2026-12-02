"""Is the star form q_V(M) = (P2 - 3P3)(V M V^dag) PSD on ALL Hermitian 2x2 M (not only M >= 0)?
i.e. min over planes V of lambda_min of the 4x4 Gram matrix of q_V in the Pauli basis of M.
usage: advherm.py d nst seed"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlib import *
from scipy.optimize import minimize
d, nst, seed = map(int, sys.argv[1:4]); n = 3; D = d**n; rng = np.random.default_rng(seed)
sz = torch.tensor(sizes(n))
PAU = [torch.eye(2, dtype=CT), torch.tensor([[0, 1], [1, 0]], dtype=CT), torch.tensor([[0, -1j], [1j, 0]], dtype=CT), torch.tensor([[1, 0], [0, -1]], dtype=CT)]
def patterns_bilinear(U):
    # q(M) quadratic: build via polarisation on Hermitian M = sum m_mu sigma_mu ; C = U M U^dag (Hermitian), need pattern of Hermitian C
    # p_T(X) for Hermitian X via purity profile of X: f_R = Tr (Tr_{R^c} X)^2
    G = torch.zeros(4, 4, dtype=torch.float64)
    def form(Mm):
        X = U @ Mm @ U.conj().T; Xr = X.reshape((d,)*(2*n)); f = []
        L = 'abcdefgh'
        for R in range(2**n):
            up = list(L[:n]); lo = list(L[n:2*n])
            for j in range(n):
                if not R >> j & 1: lo[j] = up[j]
            keep = [j for j in range(n) if R >> j & 1]
            Y = torch.einsum(''.join(up)+''.join(lo)+'->'+''.join(up[j] for j in keep)+''.join(lo[j] for j in keep), Xr)
            m = d**len(keep); Y = Y.reshape(m, m); f.append((Y*Y.T).sum().real)
        p = walsh(torch.stack(f), n)
        return p[sz == 2].sum() - 3*p[sz == 3].sum()
    for i in range(4):
        G[i, i] = form(PAU[i])
    for i in range(4):
        for j in range(i+1, 4):
            G[i, j] = G[j, i] = (form(PAU[i]+PAU[j]) - G[i, i] - G[j, j])/2
    return G
def val(x):
    Z = torch.complex(x[:2*D], x[2*D:]).reshape(D, 2); U, _ = torch.linalg.qr(Z)
    return torch.linalg.eigvalsh(patterns_bilinear(U))[0]
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
best = 1e9
for k in range(nst):
    res = minimize(fg, rng.standard_normal(4*D), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
    best = min(best, res.fun)
print(f'min over planes of lambda_min(star form on Herm(2)), d={d}: {best:+.4e}')
