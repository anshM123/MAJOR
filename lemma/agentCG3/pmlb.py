"""Rigorous lower bound on tau_{L|K} roof via plane-compressed Wootters concurrences (Minkowski):
   C_I(rho)^2 >= sum_{row-pairs pi of an ONB of K-space} C(rho^pi)^2. Optimise the ONB."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from scipy.stats import unitary_group
sy = np.array([[0, -1j], [1j, 0]]); J = np.kron(sy, sy)
def conc(r):
    w, Q = np.linalg.eigh((r + r.conj().T) / 2); sq = Q @ np.diag(np.sqrt(np.clip(w, 0, None))) @ Q.conj().T
    l = np.sort(np.sqrt(np.clip(np.linalg.eigvalsh(sq @ J @ r.conj() @ J @ sq), 0, None)))[::-1]
    return max(0, l[0] - l[1] - l[2] - l[3])
n, m = 3, 2; x = np.load(sys.argv[1]); D = 2**n
psi = (x[:2*D] + 1j * x[2*D:]).reshape((2,)*n + (2,))
M = psi.reshape(-1, 2); tau = 4 * np.linalg.det(M.T @ M.conj()).real
def lb(K, Uk):
    rest = [j for j in range(n) if j not in K]
    A = psi.transpose(*rest, *K, n).reshape(2**len(rest), 4, 2)
    A = np.einsum('ab,rbl->ral', Uk, A)
    tot = 0
    for (a, b) in itertools.combinations(range(4), 2):
        B = A[:, [a, b], :].reshape(A.shape[0], 4); r = B.T @ B.conj()
        tot += conc(r)**2
    return tot
rng = np.random.default_rng(0); total = 0
for K in itertools.combinations(range(n), m):
    best = max(lb(K, unitary_group.rvs(4, random_state=rng)) for _ in range(300))
    best = max(best, lb(K, np.eye(4))); total += best
    print(K, 'LB tau_L|K =', best / tau, '(units of tau)')
print('sum LB / (2 tau) =', total / (2 * tau))
