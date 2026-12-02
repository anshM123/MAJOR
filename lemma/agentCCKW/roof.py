"""R(rho) = Tr(rho) * min_{rank-1 POVM e_k on B} sum_k 4 det(M_k)/Tr(M_k),  M_k = <e_k|rho|e_k>_B.
Optimisation gives an UPPER bound on R (so T - R_found is a LOWER bound on max-variance V)."""
import numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
def _val(x, rt, d, K):
    p = torch.tensor(x, requires_grad=True)
    W = torch.complex(p[:K*d], p[K*d:]).reshape(K, d)
    G = W.conj().T @ W; w, U = torch.linalg.eigh(G)
    Q = W @ (U @ torch.diag((w.clamp(min=1e-14))**-0.5).to(W.dtype) @ U.conj().T)
    R4 = rt.reshape(2, d, 2, d)
    M = torch.einsum('ka,lamb,kb->klm', Q, R4, Q.conj())   # M_k[l,m] (e_k = conj row)
    tr = torch.real(M[:, 0, 0] + M[:, 1, 1]); det = torch.real(M[:, 0, 0]*M[:, 1, 1] - M[:, 0, 1]*M[:, 1, 0])
    v = torch.sum(4*det/(tr + 1e-15)) * torch.real(torch.trace(rt))
    v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
def roof(rho, d, K=None, starts=4, rng=None, x0=None):
    K = K or d*d; rng = rng or np.random.default_rng(0); rt = torch.tensor(rho)
    best = (np.inf, None)
    for s in range(starts):
        x = x0 if (s == 0 and x0 is not None) else rng.standard_normal(2*K*d)
        r = minimize(_val, x, args=(rt, d, K), jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        if r.fun < best[0]: best = (r.fun, r.x)
    return best
