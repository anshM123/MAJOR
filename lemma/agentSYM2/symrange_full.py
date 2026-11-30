"""All-rank spectrum of q_{n,s} on operators with range in Sym^n(C^3) and ARBITRARY co-range.

Space: C in Sym^n (x) (C^3*)^{(x)n}.  q is invariant under the diagonal torus, so it is block diagonal in the charge
wt(x) - wt(y).  Every U(3)-irrep has a zero-weight vector here (total degree 0), so the charge-0 sector
  C = sum_y c_y |alpha(y)><y|      (y in [3]^n, |alpha> normalised Dicke state of type alpha(y))
already carries every eigenvalue of q.  In this basis
  Tr_J C = sum_z d_z |alpha(z)><z|,  d_z = sum_{y_J} c_{(z,y_J)} sqrt(mult(alpha(z)) / mult(alpha(z)+alpha(y_J))).
Q = sum_J (-s)^{|J|} M_J^T M_J, and by S_n symmetry of Q,  sum_{|J|=j} M_J^T M_J =: T_j.
"""
import numpy as np, itertools, sys
from math import factorial
import scipy.sparse as sp


def mult(al):
    r = factorial(sum(al))
    for x in al: r //= factorial(x)
    return r


def occ(w):
    return (w.count(0), w.count(1), w.count(2))


def MJ(n, J):
    words = list(itertools.product(range(3), repeat=n))
    idx = {w: i for i, w in enumerate(words)}
    Jc = [i for i in range(n) if i not in J]
    m = len(Jc)
    sub = {w: i for i, w in enumerate(itertools.product(range(3), repeat=m))}
    r, c, v = [], [], []
    for w in words:
        z = tuple(w[i] for i in Jc)
        r.append(sub[z]); c.append(idx[w])
        v.append(np.sqrt(mult(occ(z)) / mult(occ(w))))
    return sp.csr_matrix((v, (r, c)), shape=(3 ** m, 3 ** n))


def Tj(n):
    """T_j = sum_{|J|=j} M_J^T M_J, j = 0..n (dense)"""
    T = []
    for j in range(n + 1):
        acc = np.zeros((3 ** n, 3 ** n))
        for J in itertools.combinations(range(n), j):
            M = MJ(n, J)
            acc += (M.T @ M).toarray()
        T.append(acc)
    return T


def sn_casimirs(n):
    """sum of transpositions acting on co-range sites (content sum), and the JM power sum sum_i X_i^2 (X_i JM)"""
    words = list(itertools.product(range(3), repeat=n))
    idx = {w: i for i, w in enumerate(words)}
    def P(a, b):
        r = []
        for w in words:
            ww = list(w); ww[a], ww[b] = ww[b], ww[a]; r.append(idx[tuple(ww)])
        return sp.csr_matrix((np.ones(len(words)), (r, range(len(words)))), shape=(len(words),) * 2)
    X = [sum((P(a, i) for a in range(i)), sp.csr_matrix((len(words),) * 2)) for i in range(n)]
    S1 = sum(X, sp.csr_matrix((len(words),) * 2))
    S2 = sum((x @ x for x in X), sp.csr_matrix((len(words),) * 2))
    return S1.toarray(), S2.toarray()


if __name__ == '__main__':
    from fractions import Fraction
    for n in range(1, int(sys.argv[1]) + 1):
        T = Tj(n)
        for s in (Fraction(2, 5), Fraction(1, 2)):
            Q = sum(float((-s) ** j) * T[j] for j in range(n + 1))
            ev = np.linalg.eigvalsh(Q)
            print(f"n={n} s={s}: lambda_min(all ranks, sym range, any co-range) = {ev[0]:+.6e}; "
                  f"#neg = {(ev < -1e-12).sum()} of {len(ev)}", flush=True)
