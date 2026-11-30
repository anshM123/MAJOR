"""Check 4: rank-<=2 minimum of q/||C||^2 over End(Sym^n C^3) at n=1,3 (s=2/5) by direct optimisation
           (brute-force partial traces through a Gram matrix built from them), vs claimed bounds 1/5, 17/375.
   Check 5: one-sided hypothesis: range in Sym^n, co-range arbitrary. Gram spectrum and low-rank optimisation."""
import itertools, sys
import numpy as np
from scipy.optimize import minimize
from fractions import Fraction
from core import sym_isometry, d

rng = np.random.default_rng(7)
letters = 'abcdefghijklmnopqrstuvwxyz'


def gram(n, s, Vout, Vin):
    """Real symmetric Gram G of q on {Vout X Vin^T}, vec(X) row-major, X of shape (Do, Di). Brute-force traces."""
    Do, Di = Vout.shape[1], Vin.shape[1]
    G = np.zeros((Do * Di, Do * Di))
    # partial trace of Vout[:,a] Vin[:,b]^T over J: linear in (a,b); do it on the tensor with free a,b indices
    To = Vout.reshape((d,) * n + (Do,)); Ti = Vin.reshape((d,) * n + (Di,))
    for r in range(n + 1):
        for J in itertools.combinations(range(n), r):
            ins = list(letters[:n]); outs = list(letters[n:2 * n])
            for j in J:
                outs[j] = ins[j]
            keep = ''.join(ins[i] for i in range(n) if i not in J) + ''.join(outs[i] for i in range(n) if i not in J)
            R = np.einsum(''.join(ins) + 'Y,' + ''.join(outs) + 'Z->' + keep + 'YZ', To, Ti)
            L = R.reshape(-1, Do * Di)
            G += (-s) ** r * (L.T @ L)
    return G


def min_rank_r(G, Do, Di, r, starts=20, maxiter=3000):
    """min over complex X = Y Z^dag of rank<=r of vec(X)^dag G vec(X)/||X||^2."""
    def f(p):
        Y = (p[:Do * r] + 1j * p[Do * r:2 * Do * r]).reshape(Do, r)
        o = 2 * Do * r
        Z = (p[o:o + Di * r] + 1j * p[o + Di * r:]).reshape(Di, r)
        X = Y @ Z.conj().T
        v = X.reshape(-1); nn = np.vdot(v, v).real
        Gv = G @ v
        val = np.vdot(v, Gv).real / nn
        gX = (2 * (Gv - val * v) / nn).reshape(Do, Di)   # d val / d conj(X) times 2
        gY = gX @ Z; gZ = gX.conj().T @ Y
        return val, np.concatenate([gY.real.ravel(), gY.imag.ravel(), gZ.real.ravel(), gZ.imag.ravel()])
    best = np.inf
    for _ in range(starts):
        p0 = rng.normal(size=2 * (Do + Di) * r)
        res = minimize(f, p0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter, 'gtol': 1e-12, 'ftol': 1e-15})
        best = min(best, res.fun)
    return best


if __name__ == '__main__':
    s = 0.4
    print('=== check 4: bosonic rank-r minima at s=2/5 ===')
    for n in [1, 2, 3, 4]:
        V, _ = sym_isometry(n); D = V.shape[1]
        G = gram(n, s, V, V)
        print(f'n={n} D={D} min eig (any rank) = {np.linalg.eigvalsh(G).min():.6f}')
        for r in range(1, D + 1) if n <= 3 else [1, 2]:
            m = min_rank_r(G, D, D, r, starts=12)
            print(f'   rank<={r}: min q/||C||^2 = {m:.6f}', flush=True)
    print('claimed bounds: n=1: 1/5 = 0.2 ; n=3: 17/375 =', 17 / 375)

    print('\n=== check 5: range in Sym^n, co-range arbitrary (Hom((C^3)^n, Sym^n)) at s=2/5 ===')
    for n in [2, 3, 4, 5]:
        V, _ = sym_isometry(n); D = V.shape[1]
        I = np.eye(d ** n)
        G = gram(n, s, V, I)
        w, U = np.linalg.eigh(G)
        vmin = U[:, 0].reshape(D, d ** n)
        sv = np.linalg.svd(vmin, compute_uv=False)
        rk = int((sv > 1e-9 * sv[0]).sum())
        print(f'n={n}: dim={G.shape[0]} min eig = {w[0]:.6f}, #negative eigs = {(w < -1e-12).sum()}, '
              f'rank of a min eigvec = {rk}  (bosonic min eig = {np.linalg.eigvalsh(gram(n, s, V, V)).min():.6f})', flush=True)
        if n <= 4:
            for r in [1, 2, 3]:
                m = min_rank_r(G, D, d ** n, r, starts=8 if n < 4 else 4)
                print(f'   rank<={r}: min q/||C||^2 = {m:.6f}', flush=True)
