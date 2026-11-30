"""Validate sym_core against brute-force partial traces in the full tensor space, and check the spectral formula."""
import itertools, numpy as np
from fractions import Fraction
from sym_core import *

rng = np.random.default_rng(1)


def sym_embed(n, d):
    B = basis(n, d)
    E = np.zeros((d ** n, len(B)))
    for k, al in enumerate(B):
        word = sum(([i] * al[i] for i in range(d)), [])
        perms = set(itertools.permutations(word))
        for p in perms:
            idx = 0
            for x in p:
                idx = idx * d + x
            E[idx, k] = 1 / np.sqrt(len(perms))
    return E


def brute_q(Cf, n, d, s):
    T = Cf.reshape([d] * (2 * n))
    q = 0.0
    for r in range(n + 1):
        for J in itertools.combinations(range(n), r):
            X = T
            # trace pairs (J_i, n+J_i); do it sequentially from highest index
            keep = [i for i in range(n) if i not in J]
            letters = 'abcdefghijklmnopqrstuvwxyz'
            sub_in = [None] * (2 * n)
            for i in range(n):
                sub_in[i] = letters[i]
                sub_in[n + i] = letters[i] if i in J else letters[i].upper()
            out = ''.join(letters[i] for i in keep) + ''.join(letters[i].upper() for i in keep)
            R = np.einsum(''.join(sub_in) + '->' + out, T)
            q += (-s) ** r * np.vdot(R, R).real
    return q


if __name__ == "__main__":
  pass
for d in ((2, 3) if __name__ == "__main__" else ()):
    for n in (1, 2, 3, 4):
        for s in (0.4, 0.5):
            E = sym_embed(n, d); D = E.shape[1]
            Y = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
            Z = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
            C = Y @ Z.conj().T
            qb = brute_q(E @ C @ E.T, n, d, s)
            qf, G = q_grad(C, n, s, d)
            cre, cim = to_unnormalised_int(C, n, d, bits=30)
            qe, F = q_exact_real_imag(cre, cim, n, Fraction(s).limit_denominator(10), d)
            w = np.array([mult(t) for t in basis(n, d)], float); sq = np.sqrt(w)
            Cr = (np.array(cre, float) + 1j * (np.array(cim, float) if cim is not None else 0)) * np.outer(sq, sq)
            qfr, _ = q_grad(Cr, n, s, d)
            # gradient check
            dC = rng.standard_normal(C.shape) + 1j * rng.standard_normal(C.shape); h = 1e-6
            num = (q_grad(C + h * dC, n, s, d)[0] - q_grad(C - h * dC, n, s, d)[0]) / (2 * h)
            ana = 2 * np.vdot(G, dC).real
            print(f"d={d} n={n} s={s}: brute {qb:+.12e} float {qf:+.12e} | rounded: exact {float(qe):+.12e} "
                  f"float {qfr:+.12e} | grad rel err {abs(num-ana)/abs(ana):.1e}")

# spectral formula: eigenvalues of the q-form on End(Sym^n C^d)
if __name__ == "__main__":
  pass
for d in ((2, 3) if __name__ == "__main__" else ()):
    for n in (2, 3, 4, 5):
        for s in (Fraction(2, 5), Fraction(1, 2)):
            D = len(basis(n, d)); M = np.zeros((D * D, D * D))
            for i in range(D * D):
                e = np.zeros(D * D); e[i] = 1
                M[:, i] = q_grad(e.reshape(D, D), n, float(s), d)[1].ravel()
            ev = np.sort(np.linalg.eigvalsh((M + M.T) / 2))
            pred = []
            for k in range(n + 1):
                m = (k + 1) ** 3 if d == 3 else 2 * k + 1
                pred += [float(gamma(n, k, s, d))] * m
            pred = np.sort(pred)
            print(f"spectrum d={d} n={n} s={s}: max|ev - gamma| = {np.abs(ev - pred).max():.1e}")
