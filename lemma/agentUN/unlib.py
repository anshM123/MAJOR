# agentUN library. Two-copy operators Gamma on (C^d)^n (x) (C^d)^n that are linear combinations of
# site-swap products F_J, and their "product norm"
#     N(Gamma) = sup |<u (x) b, Gamma (a (x) w)>|  over unit u,b,a,w in (C^d)^n,
# which equals the S_1 -> B norm of the associated map Psi (U(n) <=> N(Gamma_s) <= 1).
# Maximisation: alternating top-singular-vector updates (exact block maximisation; Gamma Hermitian).
import numpy as np, itertools

def apply_swapfun(lam, z, n, d):
    """lam: dict frozenset(J) -> coeff. z: array of shape (d,)*2n (copy1 sites 0..n-1, copy2 sites n..2n-1)."""
    out = np.zeros_like(z)
    for J, c in lam.items():
        if c == 0: continue
        perm = list(range(2 * n))
        for i in J: perm[i], perm[n + i] = n + i, i
        out += c * np.transpose(z, perm)
    return out

def lam_s(n, s):
    """Gamma_s = (1/s) prod (I - s F_i) - (1/s - 1) I  as dict."""
    lam = {}
    for r in range(n + 1):
        for J in itertools.combinations(range(n), r):
            lam[frozenset(J)] = 1.0 if r == 0 else -(-s) ** (r - 1)
    return lam

def prodnorm(apply, n, d, starts=20, iters=400, seed=0, tol=1e-13, ret=False):
    rng = np.random.default_rng(seed); D = d ** n; best = (-1, None)
    for st in range(starts):
        a = rng.normal(size=D) + 1j * rng.normal(size=D); a /= np.linalg.norm(a)
        w = rng.normal(size=D) + 1j * rng.normal(size=D); w /= np.linalg.norm(w)
        old = -1
        for it in range(iters):
            Z = apply(np.multiply.outer(a, w).reshape((d,) * (2 * n)), n, d).reshape(D, D)
            U, S, Vh = np.linalg.svd(Z); u = U[:, 0]; b = Vh[0]  # <u (x) b, Z> = u^H Z conj(b), max at u = U[:,0], b = Vh[0]
            Z2 = apply(np.multiply.outer(u, b).reshape((d,) * (2 * n)), n, d).reshape(D, D)
            U2, S2, Vh2 = np.linalg.svd(Z2); a = U2[:, 0]; w = Vh2[0]  # <Z2, a (x) w> maximised likewise
            val = S2[0]
            if abs(val - old) < tol: break
            old = val
        if val > best[0]: best = (val, (u, b, a, w))
    return best if ret else best[0]

def form(apply, u, b, a, w, n, d):
    Z = apply(np.multiply.outer(a, w).reshape((d,) * (2 * n)), n, d).reshape(-1)
    return np.vdot(np.multiply.outer(u, b).reshape(-1), Z)
