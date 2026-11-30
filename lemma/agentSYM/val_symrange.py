"""Validate symrange.py against brute force in the full co-range space (C^3)^{(x)n}, n <= 4,
and check the Young-subgroup reduction claim (balanced blocks give the full-space minimum)."""
import itertools, numpy as np
from sym_core import basis
from symrange import min_corange
from validate import sym_embed

rng = np.random.default_rng(5)


def full_form(xs, n, s):
    """brute-force 2*3^n Hermitian form: Lambda^{(x)n}(conj(x_a) x_b^T) with Lambda(Z) = Tr(Z) I - s Z (UA 2.4)"""
    d = 3
    Lam = np.zeros((9, 9))  # acts on vec(Z) (row-major 3x3)
    for i in range(3):
        for k in range(3):
            Lam[i * 3 + i, k * 3 + k] += 1.0
    Lam -= s * np.eye(9)
    blocks = [[None] * 2 for _ in range(2)]
    for a in range(2):
        for b in range(2):
            Z = np.outer(xs[a].conj(), xs[b]).reshape([3] * (2 * n))
            # reorder to site-paired (r1 c1 r2 c2 ...) and apply Lam on each pair
            perm = [v for i in range(n) for v in (i, n + i)]
            Zp = Z.transpose(perm).reshape([9] * n)
            for site in range(n):
                Zp = np.moveaxis(np.tensordot(Lam, Zp, axes=([1], [site])), 0, site)
            Zb = Zp.reshape([3, 3] * n).transpose([2 * i for i in range(n)] + [2 * i + 1 for i in range(n)])
            blocks[a][b] = Zb.reshape(3 ** n, 3 ** n)
    M = np.block(blocks)
    return (M + M.conj().T) / 2


def brute_q(C, n, s):
    from validate import brute_q as bq
    return bq(C, n, 3, s)


import sys
for n in [int(a) for a in sys.argv[1:]] or (2, 3, 4):
    for s in (0.4, 0.5):
        E = sym_embed(n, 3); D = E.shape[1]
        X = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
        Q, _ = np.linalg.qr(X); xs = [Q[:, 0], Q[:, 1]]
        xf = [E @ x for x in xs]
        M = full_form(xf, n, s)
        evf, Vf = np.linalg.eigh(M)
        # consistency of the full form with the definition of q (one random co-range)
        y = rng.standard_normal((3 ** n, 2)) + 1j * rng.standard_normal((3 ** n, 2))
        C = xf[0][:, None] * y[:, 0].conj()[None, :] + xf[1][:, None] * y[:, 1].conj()[None, :]
        # q = sum_ab y_a^dag G_ab y_b with G_ab = Lam(conj x_a x_b^T)  (UA convention: conj on co-range vectors)
        yy = np.concatenate([y[:, 0].conj(), y[:, 1].conj()])
        lhs = (yy.conj() @ M @ yy).real
        rhs = brute_q(C, n, s)
        lam, _, bl = min_corange(xs, n, s)
        print(f"n={n} s={s}: full-space lambda_min = {evf[0]:+.12f}  Young-reduced {bl} = {lam:+.12f};  "
              f"form check |lhs-rhs| = {abs(lhs-rhs):.1e}")
