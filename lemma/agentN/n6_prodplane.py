"""Common plane V = span(f1,f2), f_j fully product.  Check the closed-form block reduction of
min_{C in L(V)} q_k(t,C)/||C||^2 (exact numerics vs blocks), and test the determinant inequality."""
import numpy as np
from nlib import q, mu
rng = np.random.default_rng(3)
def blocks(y, t):
    k = len(y); Y = np.prod(y); mu_ = mu(k, t); P = np.sqrt(Y)
    B1 = (1-t)**k - np.prod(y - t) - mu_*(1-Y)
    B2 = np.prod(1 - t*y) - (1-t)**k*Y - mu_*(1-Y)
    N11 = (1-t)**k + np.prod(y - t) - mu_*(1+Y)
    N22 = np.prod(1 - t*y) + Y*((1-t)**k - mu_) - mu_*(1+Y)
    N12 = 2*P*t*(1-t)**(k-1)
    return B1, B2, N11, N22, N12
# 1. exact check at d=2, k=3
d, k, t = 2, 3, 0.41
th = rng.uniform(0, np.pi/2, k); x = np.cos(th)
f1 = np.array([1.0]); f2 = np.array([1.0])
for i in range(k):
    f1 = np.kron(f1, [1, 0]); f2 = np.kron(f2, [np.cos(th[i]), np.sin(th[i])])
Fm = np.stack([f1, f2], 1)
# form on c: C = sum c_jl f_j f_l^T
basis = [np.outer(Fm[:, j], Fm[:, l]) for j in range(2) for l in range(2)]
from nlib import Kmap
Mq = np.array([[np.vdot(Bm, Kmap(Bn, d, k, t)) for Bn in basis] for Bm in basis]).real
Gq = np.array([[np.vdot(Bm, Bn) for Bn in basis] for Bm in basis]).real
from scipy.linalg import eigh
ev = eigh(Mq - mu(k, t)*Gq, Gq, eigvals_only=True)
B1, B2, N11, N22, N12 = blocks(x**2, t)
evN = np.linalg.eigvalsh(np.array([[N11, N12], [N12, N22]]))
# block eigenvalues are w.r.t. Gram, so compare signs / generalized eigenvalues: block A Gram = [[1+Y,2P],[2P,1+Y]]
Y = np.prod(x**2); P = np.sqrt(Y)
GA = np.array([[1+Y, 2*P], [2*P, 1+Y]]); NA = np.array([[N11, N12], [N12, N22]])
evA = eigh(NA, GA, eigvals_only=True)
print("exact generalised eigenvalues of (M - mu G, G):", np.round(np.sort(ev), 8))
print("block predictions:", np.round(np.sort(np.r_[evA, B1/(1-Y), B2/(1-Y)]), 8))
# 2. random test of the determinant inequality
worst = np.inf
for trial in range(200000):
    k = rng.integers(2, 9); t = rng.uniform(0, 0.5)
    mode = rng.integers(3)
    if mode == 0: y = rng.uniform(0, 1, k)
    elif mode == 1: y = rng.choice([0, 1, rng.uniform()], k)
    else: y = 1 - rng.uniform(0, 1, k)**4
    B1, B2, N11, N22, N12 = blocks(y, t)
    val = min(B1, B2, N11, N22, N11*N22 - N12**2)
    sc = val / (t*(1-t)**(k-1) + 1e-300)
    if sc < worst: worst = sc; arg = (k, t, y)
print("min over random tests of min(blocks, det)/(t(1-t)^(k-1)) =", worst, arg)
