"""Check 5 (larger n): min eigenvalue of q on Hom((C^3)^n, Sym^n) (range symmetric, co-range arbitrary) at s=2/5,
by Lanczos. Matvec uses the pair identity q(C) = <<C| B^{(x)n} |C>>, B = I - 3s|phi><phi| on (output site i, input site i);
the identity is first checked against brute-force partial traces (check45.gram) at n=2,3."""
import numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from core import sym_isometry, d
from check45 import gram  # brute-force Gram (importing runs nothing heavy? see guard)

s = 0.4
phi = np.eye(d).reshape(-1) / np.sqrt(d)
B = (np.eye(d * d) - 3 * s * np.outer(phi, phi)).reshape(d, d, d, d)  # B[o,i,o',i']


def apply_pairB(Cf, n):
    T = Cf.reshape((d,) * (2 * n))
    for i in range(n):
        # contract B[o,i,o',i'] with T axes (i, n+i) = (o', i')
        T = np.tensordot(B, T, axes=([2, 3], [i, n + i]))  # new axes (o,i) at front
        T = np.moveaxis(T, [0, 1], [i, n + i])
    return T.reshape(d ** n, d ** n)


def op(n, Vo, Vi):
    Do, Di = Vo.shape[1], Vi.shape[1]
    def mv(x):
        X = x.reshape(Do, Di)
        Cf = Vo @ X @ Vi.T
        return (Vo.T @ apply_pairB(Cf, n) @ Vi).reshape(-1)
    return LinearOperator((Do * Di, Do * Di), matvec=mv, dtype=float), mv


if __name__ == '__main__':
    for n in [2, 3]:
        V, _ = sym_isometry(n); I = np.eye(d ** n)
        G = gram(n, s, V, I)
        _, mv = op(n, V, I)
        Gp = np.array([mv(e) for e in np.eye(G.shape[0])]).T
        print(f'pair identity vs brute force, n={n}: max diff {np.abs(G - Gp).max():.2e}')
    for n in [6, 7]:
        V, _ = sym_isometry(n); I = np.eye(d ** n)
        A, _ = op(n, V, I)
        w = eigsh(A, k=3, which='SA', tol=1e-10, return_eigenvectors=False)
        Ab, _ = op(n, V, V)
        wb = eigsh(Ab, k=3, which='SA', tol=1e-10, return_eigenvectors=False)
        print(f'n={n}: range-only dim={A.shape[0]} lowest eigs={np.sort(w)}; bosonic lowest eigs={np.sort(wb)}', flush=True)
