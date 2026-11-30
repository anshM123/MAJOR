"""Check 1: q(C) (brute-force partial traces on (C^3)^n) == sum_k gamma_{n,k} ||Pi_k C||^2,
Pi_k from the adjoint Casimir; gamma from the integral formula. Also full Gram comparison for n<=4."""
import sys, time
import numpy as np
from fractions import Fraction
from core import *

rng = np.random.default_rng(12345)
S_LIST = [Fraction(2, 5), Fraction(1, 2), Fraction(1, 3)]


def randC(D, r, kind):
    Y = rng.normal(size=(D, r)) + 1j * rng.normal(size=(D, r))
    if kind == 'herm':
        sg = rng.choice([-1.0, 1.0], size=r)
        return Y @ np.diag(sg) @ Y.conj().T
    if kind == 'psd':
        return Y @ Y.conj().T
    if kind == 'real':
        Y = Y.real; Z = rng.normal(size=(D, r)); return Y @ Z.T
    Z = rng.normal(size=(D, r)) + 1j * rng.normal(size=(D, r))
    return Y @ Z.conj().T


worst = 0.0
for n in range(2, 8):
    t0 = time.time()
    V, occs = sym_isometry(n)
    D = V.shape[1]
    P, cas = casimir_projectors(n, V)
    # sanity: projectors sum to identity, orthogonal
    assert np.allclose(sum(P), np.eye(D * D))
    gam = {s: [float(gamma_int(n, k, s)) for k in range(n + 1)] for s in S_LIST}
    ranks = sorted(set([1, 2, 3, D]))
    for r in ranks:
        for kind in ['herm', 'psd', 'nonherm', 'real']:
            C = randC(D, r, kind)
            assert np.linalg.matrix_rank(C) == r
            C /= np.linalg.norm(C)
            Cf = V @ C @ V.conj().T
            norms = ptrace_norms(Cf, n)
            # symmetric check: depends only on |J|
            vec = C.reshape(-1)
            pk = [float(np.real(vec.conj() @ Pk @ vec)) for Pk in P]
            for s in S_LIST:
                qb = sum(float((-s) ** len(J)) * v for J, v in norms.items())
                qd = sum(g * x for g, x in zip(gam[s], pk))
                err = abs(qb - qd)
                worst = max(worst, err)
                if err > 1e-10:
                    print('MISMATCH', n, r, kind, s, qb, qd)
    print(f'n={n} D={D} Casimir eigenvalues={np.round(cas, 6).tolist()} ranks={ranks} '
          f'worst so far={worst:.2e} ({time.time()-t0:.1f}s)', flush=True)

# Full Gram comparison for n = 2,3,4 at s = 2/5 and 1/2
for n in range(2, 5):
    V, occs = sym_isometry(n)
    D = V.shape[1]
    P, _ = casimir_projectors(n, V)
    for s in [Fraction(2, 5), Fraction(1, 2)]:
        # Gram G with q(C) = vec(C)^dag G vec(C): build L_J columns
        G = np.zeros((D * D, D * D), dtype=complex)
        cols = {}
        for a in range(D * D):
            E = np.zeros(D * D); E[a] = 1
            Cf = V @ E.reshape(D, D) @ V.T
            T = Cf.reshape((3,) * (2 * n))
            letters = 'abcdefghijklmnop'
            for r in range(n + 1):
                for J in itertools.combinations(range(n), r):
                    ins = list(letters[:n]); outs = list(letters[n:2 * n])
                    for j in J:
                        outs[j] = ins[j]
                    keep = ''.join(ins[i] for i in range(n) if i not in J) + ''.join(outs[i] for i in range(n) if i not in J)
                    R = np.einsum(''.join(ins) + ''.join(outs) + '->' + keep, T).reshape(-1)
                    cols.setdefault(J, []).append(R)
        for J, cl in cols.items():
            L = np.array(cl).T
            G += float((-s) ** len(J)) * (L.conj().T @ L)
        G2 = sum(float(gamma_int(n, k, s)) * P[k] for k in range(n + 1))
        print(f'Gram n={n} s={s}: max|G - sum gamma_k Pi_k| = {np.max(np.abs(G - G2)):.2e}; '
              f'eig min={np.linalg.eigvalsh(G).min():.6f}')
print('WORST pointwise error', worst)
