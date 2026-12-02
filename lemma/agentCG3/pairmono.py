"""Test 'uniform monogamy'  sum_{|K|=m} tau_{L|K}(rho_KL) <= C(n-1,m-1) tau_{L|[n]}  (tau = I-concurrence roof^2,
pure psi on n qubits (x) L). Roof by optimisation over m_dec-term decompositions; envelope gradient for outer max.
usage: python3 -I pairmono.py n m starts seed"""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from math import comb
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
n, m, starts, seed = map(int, sys.argv[1:5]); rng = np.random.default_rng(seed)
D = 2**n; KS = list(itertools.combinations(range(n), m)); NDEC = 6
def cI(x):   # x: (dK, 2) -> 2 sqrt det(x^dag x)
    G = x.conj().T @ x; return 2 * torch.sqrt(torch.clamp(torch.real(torch.linalg.det(G)), min=1e-30))
def vecs(psi, K):   # decomposition vectors of rho_{KL}: index by complement basis
    rest = [j for j in range(n) if j not in K]
    A = psi.permute(*rest, *K, n).reshape(2**len(rest), 2**len(K), 2)
    return A   # (r, dK, 2)
def roof(A, Winit=None):
    r = A.shape[0]
    def f(w):
        W = torch.tensor(w, requires_grad=True); Wc = torch.complex(W[:NDEC*r], W[NDEC*r:]).reshape(NDEC, r)
        Q, _ = torch.linalg.qr(Wc)   # NDEC x r isometry
        X = torch.einsum('sr,rkl->skl', Q, A.detach())
        v = sum(cI(X[s]) for s in range(NDEC)); v.backward()
        return v.item(), W.grad.numpy().copy()
    best = (1e9, None)
    for t in range(3):
        w0 = Winit if (Winit is not None and t == 0) else rng.standard_normal(2*NDEC*r)
        res = minimize(f, w0, jac=True, method='L-BFGS-B', options={'maxiter': 500})
        if res.fun < best[0]: best = (res.fun, res.x)
    return best
def ratio(psi, Ws, grad=False):
    M = psi.reshape(-1, 2); tau = 4 * torch.real(torch.linalg.det(M.T @ M.conj()))
    tot = 0; newW = []
    for i, K in enumerate(KS):
        A = vecs(psi, K); r = A.shape[0]
        val, w = roof(A, Ws[i] if Ws else None); newW.append(w)
        W = torch.tensor(w); Q, _ = torch.linalg.qr(torch.complex(W[:NDEC*r], W[NDEC*r:]).reshape(NDEC, r))
        X = torch.einsum('sr,rkl->skl', Q, A); tot = tot + sum(cI(X[s]) for s in range(NDEC))**2
    return tot / (comb(n-1, m-1) * tau), newW
best = 0
for s in range(starts):
    x = rng.standard_normal(2*2*D); Ws = None
    for it in range(25):   # crude projected gradient ascent with envelope gradient
        p = torch.tensor(x, requires_grad=True); psi = torch.complex(p[:2*D], p[2*D:]).reshape((2,)*n + (2,))
        R, Ws = ratio(psi, Ws); R.backward(); g = p.grad.numpy()
        x = x + 0.3 * g / (np.linalg.norm(g) + 1e-12) * np.linalg.norm(x) * 0.2
    np.save(f'pm_{n}_{m}_{s}.npy', x); best = max(best, R.item()); print(f' start {s}: ratio {R.item():.6f}', flush=True)
print(f'n={n} m={m}: max sum_K tau_L|K / (C(n-1,m-1) tau) = {best:.6f}')
