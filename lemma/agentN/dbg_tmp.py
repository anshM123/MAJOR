import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/agentN')
from nlib import Kmap, mu
from itertools import combinations
rng = np.random.default_rng(3); d, k, t = 2, 3, 0.41
th = rng.uniform(0, np.pi/2, k); x = np.cos(th)
f1 = np.array([1.0]); f2 = np.array([1.0])
for i in range(k):
    f1 = np.kron(f1, [1, 0]); f2 = np.kron(f2, [np.cos(th[i]), np.sin(th[i])])
Fm = np.stack([f1, f2], 1)
basis = [np.outer(Fm[:, j], Fm[:, l]) for j in range(2) for l in range(2)]
Mq = np.array([[np.vdot(Bm, Kmap(Bn, d, k, t)) for Bn in basis] for Bm in basis]).real
G = lambda X: np.kron([[1, X], [X, 1]], [[1, X], [X, 1]])
Mf = np.zeros((4, 4))
for r in range(k+1):
    for J in combinations(range(k), r):
        xJ = np.prod([x[i] for i in J]); xc = np.prod([x[i] for i in range(k) if i not in J])
        D = np.diag([1, xJ, xJ, 1]); Mf += (-t)**r * D @ G(xc) @ D
print(np.round(Mq, 5)); print(np.round(Mf, 5))
ep = np.array([1, 1])/np.sqrt(2); em = np.array([1, -1])/np.sqrt(2)
h1 = (np.kron(ep, ep) + np.kron(em, em))/np.sqrt(2); h2 = (np.kron(ep, ep) - np.kron(em, em))/np.sqrt(2)
H = np.stack([h1, h2], 1)
y = x**2; Y = np.prod(y); P = np.sqrt(Y)
print("numeric block A:", np.round(H.T @ Mf @ H, 6))
print("formula A11,A12,A22:", (1-t)**k + np.prod(y-t), 2*P*(1-t)**k, np.prod(1-t*y) + Y*(1-t)**k)
print("h1,h2:", h1, h2)
from scipy.linalg import eigh
Gq = np.array([[np.vdot(Bm, Bn) for Bn in basis] for Bm in basis]).real
m_ = mu(k, t)
print("GA numeric", np.round(H.T @ Gq @ H, 6), "formula", [[1+Y, 2*P], [2*P, 1+Y]])
print(eigh(H.T@(Mf-m_*Gq)@H, H.T@Gq@H, eigvals_only=True), eigh(Mf-m_*Gq, Gq, eigvals_only=True))
