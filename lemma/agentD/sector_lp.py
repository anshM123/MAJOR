"""Two-replica (degree-4) LP for the isotropic skew endpoint in O(3)-sector variables,
S_n-symmetrised.  Variables p_c, c = (c0,c1,c2) compositions of n:
   p_rho = ||Pi_rho(|z><z|)||^2 (z(x)zbar block), e = N^{(x)n} p (z(x)z block),
   p = M^{(x)n} p (replica swap / purity symmetry), e_{0^n} = 0 (isotropy), sum p = 1.
Objective Q = sum_{#1 odd} (-1/2)^{#0} p_rho.
This is exactly the cone of all Rains / shadow / MacWilliams / weight-enumerator
relations for the pair (A_K, B_K); see D.md section 2."""
import numpy as np, itertools, sys
from math import comb, factorial
from scipy.optimize import linprog
from numpy.polynomial import polynomial as P

Mmat = np.array([[1/3, 1/3, 1/3], [1, .5, -.5], [5/3, -5/6, 1/6]])
Nmat = np.array([[1/3, -1/3, 1/3], [1, -.5, -.5], [5/3, 5/6, 1/6]])

def comps(n):
    return [(a, b, n - a - b) for a in range(n + 1) for b in range(n + 1 - a)]

def mult(c):
    return factorial(sum(c)) // (factorial(c[0]) * factorial(c[1]) * factorial(c[2]))

def sym_matrix(Mat, n):
    """(Mat^{(x)n} p)_c = sum_{c'} R[c, c'] p_{c'} for S_n-symmetric p."""
    C = comps(n); idx = {c: i for i, c in enumerate(C)}
    R = np.zeros((len(C), len(C)))
    for c in C:
        # polynomial in x0,x1,x2 : prod_j (sum_k Mat[j,k] x_k)^{c_j}
        poly = {(0, 0, 0): 1.0}
        for j in range(3):
            for _ in range(c[j]):
                new = {}
                for mon, v in poly.items():
                    for k in range(3):
                        m2 = list(mon); m2[k] += 1; m2 = tuple(m2)
                        new[m2] = new.get(m2, 0) + v * Mat[j, k]
                poly = new
        for mon, v in poly.items():
            # coefficient sums over all sigma with composition mon -> divide by mult? no:
            # sum_{sigma of comp mon} prod Mat = coefficient (each sigma counted once)
            R[idx[c], idx[mon]] = v
    return C, R

def build(n):
    C, RM = sym_matrix(Mmat, n)
    _, RN = sym_matrix(Nmat, n)
    m = np.array([mult(c) for c in C], float)
    obj = np.array([((c[1] % 2) == 1) * (-0.5) ** c[0] for c in C]) * m
    return C, RM, RN, m, obj

def solve(n, extra=None, verbose=True):
    C, RM, RN, m, obj = build(n)
    k = len(C)
    A_eq = [RM - np.eye(k)]; b_eq = [np.zeros(k)]
    A_eq.append(m[None, :]); b_eq.append([1.0])
    i0 = C.index((n, 0, 0))
    A_eq.append(RN[i0][None, :]); b_eq.append([0.0])
    A_ub = [-RN]; b_ub = [np.zeros(k)]
    if extra is not None:
        A_ub.append(extra[0]); b_ub.append(extra[1])
    res = linprog(obj, A_ub=np.vstack(A_ub), b_ub=np.concatenate(b_ub),
                  A_eq=np.vstack(A_eq), b_eq=np.concatenate(b_eq),
                  bounds=[(0, None)] * k, method='highs')
    return C, res

if __name__ == '__main__':
    for n in range(1, int(sys.argv[1]) + 1 if len(sys.argv) > 1 else 9):
        C, res = solve(n)
        print(n, 'LP min of Q (degree-4 relaxation):', res.fun)
