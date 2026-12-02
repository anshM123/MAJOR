"""Operator form of the star: M(phi) = sum_{k=1..3} [2 phi_{kL} - phi_k - phi_L] (x) identities  <= 0 ?
phi = state on H1 H2 H3 (dim d each) (x) L (qubit).  usage: advM.py d nst seed -> max over phi of lambda_max(M(phi))"""
import sys, numpy as np, torch
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)
d, nst, seed = map(int, sys.argv[1:4]); dims = [d, d, d, 2]; D = int(np.prod(dims)); rng = np.random.default_rng(seed)
def red(rho, keep):
    X = rho.reshape(dims+dims); up = list('abcd'); lo = list('efgh')
    for j in range(4):
        if j not in keep: lo[j] = up[j]
    out = ''.join(up[j] for j in keep)+''.join(lo[j] for j in keep)
    Y = torch.einsum(''.join(up)+''.join(lo)+'->'+out, X); m = int(np.prod([dims[j] for j in keep])); return Y.reshape(m, m)
def embed(op, keep):   # op on sites keep (in order), identity elsewhere -> D x D
    full = op; order = list(keep)
    for j in range(4):
        if j not in keep: full = torch.kron(full, torch.eye(dims[j], dtype=op.dtype)); order.append(j)
    X = full.reshape([dims[j] for j in order]*2); perm = [order.index(j) for j in range(4)]
    return X.permute(perm+[4+p for p in perm]).reshape(D, D)
def M(rho):
    out = 0
    for k in range(3): out = out + 2*embed(red(rho, [k, 3]), [k, 3]) - embed(red(rho, [k]), [k]) - embed(red(rho, [3]), [3])
    return out
def val(x):
    v = torch.complex(x[:D], x[D:]); v = v/v.norm(); return -torch.linalg.eigvalsh(M(torch.outer(v, v.conj())))[-1]
def fg(x):
    xt = torch.tensor(x, requires_grad=True); f = val(xt); f.backward(); return f.item(), xt.grad.numpy().copy()
best = -1e9
for k in range(nst):
    res = minimize(fg, rng.standard_normal(2*D), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    best = max(best, -res.fun)
print(f'max_phi lambda_max(M(phi)), d={d}: {best:+.4e}')
