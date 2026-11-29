"""Can f^pm_n be written as  sum (f^sigma_{k} (x) EB on the other sites) + SOS ?
All objects live in the commutative O(3)^n-invariant algebra.  Superoperators
are coefficient vectors in the superop basis E_tau (E0=Omega/3, E1=(I-F)/2,
E2=(I+F)/2-Omega/3 on row(x)col).  They are converted to quartic-form
coefficients (u (x) v ordering) by Cv^{(x)n}; quartic forms are compared modulo
ker(1+S).  SOS = nonnegative quartic coefficient vector.

Blocks used (all are positive maps given EP_k):
  B(i-set R, sigma, rays): P^sigma_{|R^c|} on sites R^c  (x)  product of twirled
  entanglement-breaking one-site maps on the sites in R  (rays r1=(5,0,2), r2=(5,0,-1)).
usage: python induct_lp.py n sign kmin
   uses blocks with |R| = n-k for k >= kmin, k < n (k = number of sites carrying P^sigma)
"""
import sys, itertools
import numpy as np
from scipy.optimize import linprog
from functools import reduce

phi = np.array([2.5, -0.5, -0.5]); psi = np.array([0.5, 1.5, 0.5])
Cv = np.array([[1/3, 1, 5/3], [1/3, 1/2, -5/6], [1/3, -1/2, 1/6]])
s = np.array([[1/3, -1, 5/3], [-1/3, 1/2, 5/6], [1/3, 1/2, 1/6]])
rays = [np.array([5., 0, 2]), np.array([5., 0, -1])]
K = lambda ms: reduce(np.kron, ms)


def Pvec_sites(n, sites, sign, eb_choice):
    """superop coefficient vector: P^sign on 'sites', EB rays on the others"""
    fa = []; fb = []
    for i in range(n):
        if i in sites:
            fa.append(phi); fb.append(psi)
        else:
            r = rays[eb_choice[i]]
            fa.append(r); fb.append(r)
    return K(fa) + sign * K(fb) if len(sites) > 0 else K(fa)


def run(n, sign, kmin, verbose=True):
    C = K([Cv] * n); S = K([s] * n); M = np.eye(3 ** n) + S
    target = M @ (C @ (K([phi] * n) + sign * K([psi] * n)))
    blocks = []; labels = []
    for k in range(kmin, n):
        for sites in itertools.combinations(range(n), k):
            others = [i for i in range(n) if i not in sites]
            for sg in (1, -1):
                for ch in itertools.product(range(2), repeat=len(others)):
                    eb = {o: c for o, c in zip(others, ch)}
                    blocks.append(M @ (C @ Pvec_sites(n, sites, sg, eb)))
                    labels.append((sites, sg, ch))
    Bm = np.array(blocks).T if blocks else np.zeros((3 ** n, 0))
    N = 3 ** n; nb = Bm.shape[1]
    # variables: g (N, SOS, >=0), mu (nb, >=0), t ; target - t*ones_form = M g + Bm mu
    one = M @ np.ones(N)  # |u|^2|v|^2 is I_q^{(x)n} = all-ones in E basis
    A_eq = np.hstack([M, Bm, one[:, None]])
    c = np.zeros(N + nb + 1); c[-1] = -1
    bounds = [(0, None)] * (N + nb) + [(None, 1)]
    r = linprog(c, A_eq=A_eq, b_eq=target, bounds=bounds, method='highs')
    if verbose:
        print('n', n, 'sign', sign, 'kmin', kmin, 'blocks', nb, 'status', r.status,
              'margin t =', -r.fun if r.status == 0 else None)
    return r, labels


if __name__ == '__main__':
    n = int(sys.argv[1]); sign = int(sys.argv[2]); kmin = int(sys.argv[3])
    run(n, sign, kmin)
