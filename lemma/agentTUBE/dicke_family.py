"""Large-n profile of the extremal family found by the generic searches:

    C = (P/sqrt2) (x) |p><q|,   p = sum_k f_k D_{m,k},  q = sum_k g_k D_{m,k}   (m = n-1 qubit Dicke states)

PROVED identities used (see RESULTS.md, Lemma F):
    R/mu_n = sigma(p,q) = <p (x) q| (x)_j (5/3 - (2/3) F_j) |p (x) q>
           = sum_j binom(m,j) (5/3)^{m-j} (-2/3)^j Tr(rho_j^p rho_j^q)       (||p|| = ||q|| = 1)
    d^2    = 1 - max_c |<c|p><c|q>|^2  over product c; for symmetric p, q a stationary symmetric
             c^{(x)m} is stationary over all products, hence (normal-slice theorem) exact if d <= 1/2.

Usage: python3 -I dicke_family.py  -> table of min (R/mu-1)/d^2 at given d, for m up to 400,
both for the sign-flip ansatz g_k = (-1)^k f_k and for free g.
"""
import sys
import numpy as np
from math import lgamma, comb
from scipy.optimize import minimize


def lbin(a, b):
    return lgamma(a + 1) - lgamma(b + 1) - lgamma(a - b + 1)


def red_coeffs(m, j):
    """c[i,l] = sqrt(C(j,i) C(m-j,l) / C(m,i+l)) for 0<=i<=j, 0<=l<=m-j."""
    i = np.arange(j + 1)[:, None]; l = np.arange(m - j + 1)[None, :]
    L = np.vectorize(lbin)
    return np.exp(0.5 * (L(j, i) + L(m - j, l) - L(m, i + l)))


def dicke_vec(j, i):
    v = np.zeros(2 ** j)
    for x in range(2 ** j):
        if bin(x).count('1') == i:
            v[x] = 1
    return v / np.linalg.norm(v)


def piA_gram(j, K):
    """G[(i,i'),(k,k')] = <D_{j,i} (x) D_{j,i'} | Pi_A^{[j]} | D_{j,k} (x) D_{j,k'}>, i,i',k,k' <= min(j,K).
    Pi_A^{[j]} = antisymmetric projector on each of the j pairs (site t of copy 1, site t of copy 2)."""
    kk = min(j, K)
    vecs = []
    for i in range(kk + 1):
        for i2 in range(kk + 1):
            w = np.kron(dicke_vec(j, i), dicke_vec(j, i2)).reshape([2] * (2 * j))
            for t in range(j):
                w = (w - np.swapaxes(w, t, j + t)) / 2
            vecs.append(w.ravel())
    V = np.array(vecs)
    return V @ V.T


class Dicke:
    """sigma = sum_j binom(m,j) (4/3)^j ||Pi_A^{[j]} (p (x) q)||^2  (all terms >= 0; exact for
    f, g supported on k <= K, since Pi_A on j pairs needs >= j excitations in total, so j <= 2K)."""

    def __init__(self, m, K):
        self.m = m; self.K = K
        self.jmax = min(m, 2 * K)
        self.G = {j: piA_gram(j, K) for j in range(self.jmax + 1)}
        self.cs = {j: red_coeffs(m, j) for j in range(self.jmax + 1)}
        self.w = {j: np.exp(lbin(m, j) + j * np.log(4 / 3)) for j in range(self.jmax + 1)}

    def sigma(self, f, g):
        f = f / np.linalg.norm(f); g = g / np.linalg.norm(g)
        m, K = self.m, self.K
        tot = 0.0
        for j in range(self.jmax + 1):
            kk = min(j, K)
            c = self.cs[j]
            # coefficient arrays a[l][i] = f_{i+l} c(i,l)
            def coef(h, l):
                out = np.zeros(kk + 1, complex)
                for i in range(kk + 1):
                    if i + l <= K and l <= m - j:
                        out[i] = h[i + l] * c[i, l]
                return out
            G = self.G[j]
            s = 0.0
            for l in range(0, min(K, m - j) + 1):
                a = coef(f, l)
                if not a.any():
                    continue
                for l2 in range(0, min(K, m - j) + 1):
                    b = coef(g, l2)
                    if not b.any():
                        continue
                    x = np.kron(a, b)
                    s += np.real(np.vdot(x, G @ x))
            tot += self.w[j] * s
        return tot

    def overlap(self, f, c0, c1):
        m = self.m
        k = np.arange(self.K + 1)
        lb = np.array([0.5 * lbin(m, kk) for kk in k])
        # <c^{(x)m}|D_{m,k}> = sqrt(C(m,k)) conj(c0)^{m-k} conj(c1)^k  (computed in logs for magnitude)
        with np.errstate(divide='ignore'):
            v = np.exp(lb + (m - k) * np.log(abs(c0) + 1e-300) + k * np.log(abs(c1) + 1e-300)) \
                * np.exp(-1j * ((m - k) * np.angle(c0) + k * np.angle(c1)))
        return np.sum(v * f)

    def dist2(self, f, g, guess=None):
        f = f / np.linalg.norm(f); g = g / np.linalg.norm(g)

        def negov(x):
            phi, chi = x
            c0 = np.cos(phi); c1 = np.sin(phi) * np.exp(1j * chi)
            return -abs(self.overlap(f, c0, c1) * np.conj(self.overlap(g, c0, c1)))
        best = None
        if guess is not None:
            starts = [guess]
        else:
            starts = [(ph, ch) for ph in (1e-3, 0.05, 0.2, 0.5) for ch in (0.0, np.pi / 2, np.pi)]
        for st in starts:
            r = minimize(negov, st, method='Nelder-Mead', options={'xatol': 1e-10, 'fatol': 1e-14, 'maxiter': 2000})
            if best is None or r.fun < best.fun:
                best = r
        return 1 - best.fun ** 2, best.x


def profile_family(m, delta, K=None, flip=True, nst=6, seed=0, Lam=1e5):
    K = min(m, K if K else 12)
    dk = Dicke(m, K)
    rng = np.random.default_rng(seed)
    state = {'g': None}

    def unpackf(x):
        f = x[:K + 1] + 0j
        if flip:
            g = f * (-1.0) ** np.arange(K + 1)
        else:
            g = x[K + 1:] + 0j
        return f, g

    def obj(x):
        f, g = unpackf(x)
        if flip:   # symmetric ansatz: nearest product is |0...0> (checked a posteriori with dist2)
            d2 = 1 - (abs(f[0] * g[0]) / (np.linalg.norm(f) * np.linalg.norm(g))) ** 2
        else:
            d2, state['g'] = dk.dist2(f, g, state['g'])
        sg = dk.sigma(f, g)
        return (sg - 1) + Lam * (d2 - delta ** 2) ** 2

    best = None
    for st in range(nst):
        x0 = np.zeros((K + 1) * (1 if flip else 2))
        x0[0] = 1
        x0[1:K + 1] = delta * rng.standard_normal(K) * 0.5 ** np.arange(1, K + 1) / np.sqrt(max(m, 1)) * 2
        if not flip:
            x0[K + 1] = 1; x0[K + 2:] = -x0[1:K + 1] * (-1) ** np.arange(1, K + 1) + 0.01 * rng.standard_normal(K)
        state['g'] = None
        r = minimize(obj, x0, method='BFGS',
                     options={'maxiter': 3000, 'gtol': 1e-10})
        f, g = unpackf(r.x)
        d2, _ = dk.dist2(f, g)
        sg = dk.sigma(f, g)
        ratio = (sg - 1) / d2
        if best is None or ratio < best[0]:
            best = (ratio, sg, np.sqrt(d2), f / np.linalg.norm(f))
    return best


if __name__ == "__main__":
    ms = [int(x) for x in sys.argv[1].split(',')]
    deltas = [float(x) for x in sys.argv[2].split(',')]
    flip = (sys.argv[3] == 'flip') if len(sys.argv) > 3 else True
    K = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    for m in ms:
        for dl in deltas:
            b = profile_family(m, dl, K=K, flip=flip)
            print(f"m={m:4d} (n={m+1}) delta={dl:.3f}: min ratio={b[0]:.5f} at d={b[2]:.4f}, R/mu={b[1]:.6f}, f[:4]={np.round(np.real(b[3][:4]),4)}", flush=True)
