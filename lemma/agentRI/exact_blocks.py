"""Exact (rational) PSD block data for the copy-symmetrised three-replica relaxations (S_3 and walled B_{2,1}(3)).

For a per-site *-algebra spanned by ops d_0..d_5 (rational 27x27), irreps are realised on rational highest-weight
spaces B (d B = B rho'(d)), with Gram Q = B^T B.  For moments m (Tr[Y d_k] per site, copy-symmetric), the block of the
twirl in that irrep is congruent to Q rho'(W), W = sum_d c_d d, c = g^{-T} m.  For the 2-dim irrep, copy symmetry and
GL(2) Schur-Weyl give, for k sites in it and spin component i (m = k - 2i), the rational matrix
     R = D^{-2} Sym^m(Q) Sym^m(X'(z)) det(X'(z))^i ,   D^{-2} = diag(1/C(m, r)),
which is congruent to the orthonormal block (see RI.md, Appendix A).  Coefficient extraction at z^n gives the
linear functional on the copy-symmetric moments.
"""
import itertools
from math import comb, factorial
import sympy as sp
import flint
import numpy as np
import rep3 as R
import walled as W


def raising_ops(kind):
    """raising operators E_01, E_12 on (C^3)^{(x)3}; kind 'S3': all replicas normal; 'PT': replica 2 dual."""
    I = sp.eye(3)
    ops = []
    for (i, j) in ((0, 1), (1, 2)):
        e = sp.zeros(3, 3); e[i, j] = 1
        ed = -e.T if kind == 'PT' else e
        ops.append(sp.kronecker_product(sp.kronecker_product(e, I), I) +
                   sp.kronecker_product(sp.kronecker_product(I, e), I) +
                   sp.kronecker_product(sp.kronecker_product(I, I), ed))
    return ops


def weight(idx, kind):
    w = [0, 0, 0]
    for r, a in enumerate(idx):
        w[a] += (-1 if (kind == 'PT' and r == 2) else 1)
    return tuple(w)


def site_irreps(kind):
    ops = [sp.Matrix(o.astype(int)) for o in (W.OPS_PT if kind == 'PT' else W.OPS_S3)]
    rais = raising_ops(kind)
    basis = list(itertools.product(range(3), repeat=3))
    weights = {}
    for k, idx in enumerate(basis):
        weights.setdefault(weight(idx, kind), []).append(k)
    out = []
    total = 0
    for wt, ks in sorted(weights.items(), reverse=True):
        # vectors in the weight space killed by raising ops
        Pm = sp.zeros(27, len(ks))
        for c, k in enumerate(ks):
            Pm[k, c] = 1
        Mcat = sp.Matrix.vstack(*[r * Pm for r in rais])
        ns = Mcat.nullspace()
        if not ns:
            continue
        B = Pm * sp.Matrix.hstack(*ns)
        # sanity: algebra-invariant
        rho = []
        for o in ops:
            X = (B.T * B).inv() * B.T * (o * B)
            assert o * B == B * X
            rho.append(X)
        Q = B.T * B
        out.append((wt, Q, rho))
    g = sp.Matrix(6, 6, lambda j, k: (ops[k] * ops[j]).trace())
    return out, g, ops


class ExactBlocks:
    def __init__(self, N, kind):
        self.N = N; self.kind = kind
        irr, g, ops = site_irreps(kind)
        self.ctx = flint.fmpq_mpoly_ctx.get(('z', 6), 'lex')
        z = self.ctx.gens()
        gi = g.T.inv()
        self.one_d = []; self.two_d = None
        for wt, Q, rho in irr:
            d = rho[0].shape[0]
            Xp = [[sum((sum((rho[dd][r, c] * gi[dd, k] for dd in range(6)), sp.Integer(0)) * 1) * 0 + 0
                       for k in range(1)) for c in range(d)] for r in range(d)]
            # X'(z)[r][c] = sum_k z_k sum_d rho(d)[r,c] gi[d,k]
            Xz = [[self.ctx.from_dict({}) for c in range(d)] for r in range(d)]
            for r in range(d):
                for c in range(d):
                    acc = self.ctx.from_dict({})
                    for k in range(6):
                        coef = sum((rho[dd][r, c] * gi[dd, k] for dd in range(6)), sp.Integer(0))
                        coef = sp.Rational(coef)
                        if coef != 0:
                            acc += flint.fmpq(int(coef.p), int(coef.q)) * z[k]
                    Xz[r][c] = acc
            if d == 1:
                self.one_d.append((wt, Xz[0][0]))
            else:
                assert d == 2 and self.two_d is None
                self.two_d = (wt, Q, Xz)
        assert len(self.one_d) == 2

    def sym_mono(self, Y, m, const=False):
        """Sym^m(Y) in the monomial basis e1^{m-r} e2^r; Y 2x2 of polys (or rationals if const)."""
        if const:
            pw = lambda x, k: x ** k
        out = [[None] * (m + 1) for _ in range(m + 1)]
        for rp in range(m + 1):
            for r in range(m + 1):
                acc = 0
                for u in range(0, min(m - r, rp) + 1):
                    v = rp - u
                    if v > r:
                        continue
                    acc = acc + comb(m - r, u) * comb(r, v) * Y[0][0] ** (m - r - u) * Y[1][0] ** u * \
                        Y[0][1] ** (r - v) * Y[1][1] ** v
                out[rp][r] = acc
        return out

    def blocks(self):
        """yield (info, matrix of flint polys) for every PSD block."""
        N = self.N; ctx = self.ctx
        wt2, Q, Xz = self.two_d
        Qr = [[Q[r, c] for c in range(2)] for r in range(2)]
        det = Xz[0][0] * Xz[1][1] - Xz[0][1] * Xz[1][0]
        x1 = self.one_d[0][1]; x2 = self.one_d[1][1]
        one = ctx.from_dict({(0,) * 6: 1})
        for k2 in range(N + 1):
            Rs = []
            for i in range(k2 // 2 + 1):
                m = k2 - 2 * i
                SX = self.sym_mono(Xz, m)
                SQ = self.sym_mono(Qr, m, const=True)
                di = det ** i if i > 0 else one
                Rm = []
                for rp in range(m + 1):
                    row = []
                    for r in range(m + 1):
                        acc = ctx.from_dict({})
                        for s in range(m + 1):
                            cq = sp.Rational(SQ[rp][s]) / comb(m, rp)
                            if cq != 0:
                                acc += flint.fmpq(int(cq.p), int(cq.q)) * (SX[s][r] if m > 0 else one)
                        row.append(acc * di)
                    Rm.append(row)
                Rs.append((m, i, Rm))
            rest = N - k2
            for ka in range(rest + 1):
                kb = rest - ka
                S = (x1 ** ka if ka else one) * (x2 ** kb if kb else one)
                for (m, i, Rm) in Rs:
                    yield ((k2, ka, kb, m), [[Rm[a][b] * S for b in range(m + 1)] for a in range(m + 1)])


def poly_to_vec(p, idx, M):
    """flint poly (homogeneous degree N) -> dict {variable index: fmpq}."""
    out = {}
    for mon, c in p.to_dict().items():
        out[idx[tuple(mon)]] = c
    return out


if __name__ == '__main__':
    for kind in ('S3', 'PT'):
        irr, g, ops = site_irreps(kind)
        print(kind, [(wt, Q.shape[0]) for wt, Q, rho in irr])
