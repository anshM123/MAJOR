"""Test of the slice inequality S_n (numerical, floating point):

    |r(z)| <= max_{s, c in C^3} |r(x_{s,c})|,    x_{s,c} = sum_k c_k z[copy s = k]   (a vector on n - 1 copies).

S_n together with EP_{n-1} (which gives |r| <= 1 on n - 1 copies for every vector, CR.md Prop. 1) would give |r| <= 1
on n copies, so S_n for all n would prove EP for all n.  We maximise the gap
    Phi(z) = |r(z)| - max_{s,c} |r(x_{s,c})|
over z: the inner max by multistart L-BFGS over c (both signs), the outer by L-BFGS on the envelope gradient.
Phi > 0 refutes S_n.

usage: python slice_test.py n outer_starts seed
"""
import sys
import time
import numpy as np
from scipy.optimize import minimize
from crlib import Forms

n = int(sys.argv[1]); starts = int(sys.argv[2]); seed = int(sys.argv[3])
rng = np.random.default_rng(seed)
fo, fs = Forms(n), Forms(n - 1)
N, M = 3 ** n, 3 ** (n - 1)


def rgrad(form, x):
    fa, fb, ga, gb = form.values(x, grad=True)
    return fb / fa, (gb * fa - ga * fb) / fa ** 2


def slices(z, s):
    T = np.moveaxis(z.reshape([3] * n), s, 0).reshape(3, M)
    return T  # row k = z with copy s fixed to k


def inner(z, tries=6):
    """max over s, c, sign of sign * r(x_c); returns value, s, c, sign."""
    best = (-np.inf, None, None, None)
    for s in range(n):
        Zs = slices(z, s)
        for sg in (+1, -1):
            for _ in range(tries):
                c0 = rng.normal(size=6)

                def f(y):
                    c = y[:3] + 1j * y[3:]
                    x = c @ Zs
                    r, G = rgrad(fs, x)
                    g = Zs.conj() @ G              # g_k = <Z_k, G>
                    gc = g.conj()                  # df = Re <conj(g)... > : gradient wrt c is conj(<G,Z_k>) = <Z_k,G>
                    gc = (Zs @ G.conj()).conj()
                    return -sg * r, -sg * np.concatenate([gc.real, gc.imag])
                res = minimize(f, c0, jac=True, method='L-BFGS-B', options={'maxiter': 500, 'gtol': 1e-12})
                if -res.fun > best[0]:
                    best = (-res.fun, s, res.x[:3] + 1j * res.x[3:], sg)
    return best


def phi_and_grad(x):
    z = x[:N] + 1j * x[N:]
    r, G = rgrad(fo, z)
    v, s, c, sg = inner(z)
    Zs = slices(z, s)
    xs = c @ Zs
    rs, Gs = rgrad(fs, xs)
    # gradient of sg * r(x_c) wrt z: slot k of copy s gets conj(c_k) Gs
    Gz_slice = np.outer(c.conj(), Gs)                       # (3, M)
    Gz = np.moveaxis(Gz_slice.reshape([3] + [3] * (n - 1)), 0, s).reshape(-1) * sg
    gr = np.sign(r) * G - Gz
    val = abs(r) - v
    return -val, -np.concatenate([gr.real, gr.imag]), abs(r), v


def check_grad():
    # sanity check of the inner c-gradient by finite differences
    z = rng.normal(size=N) + 1j * rng.normal(size=N)
    Zs = slices(z, 0)
    c = rng.normal(size=3) + 1j * rng.normal(size=3)
    def rr(c):
        return fs.ratio(c @ Zs)
    x = c @ Zs
    r, G = rgrad(fs, x)
    gc = (Zs @ G.conj()).conj()
    dc = rng.normal(size=3) + 1j * rng.normal(size=3)
    h = 1e-6
    fd = (rr(c + h * dc) - rr(c - h * dc)) / (2 * h)
    an = np.real(np.vdot(gc, dc))
    print(f'grad check (inner): fd {fd:.8f} analytic {an:.8f}', flush=True)


check_grad()
t0 = time.time()
print(f'n={n} starts={starts} seed={seed}', flush=True)
worst = -np.inf
for k in range(starts):
    kind = ['rand', 'thick_r-', 'near'][k % 3]
    z = rng.normal(size=N) + 1j * rng.normal(size=N)
    if kind == 'near':
        v = np.ones(1, complex)
        for _ in range(n):
            w = rng.normal(size=3) + 1j * rng.normal(size=3)
            v = np.kron(v, w / np.linalg.norm(w))
        z = v + 0.5 * z / np.sqrt(N)
    z /= np.linalg.norm(z)
    x = np.concatenate([z.real, z.imag])
    hist = []
    for it in range(60):
        f, g, rz, v = phi_and_grad(x)
        hist.append(-f)
        # backtracking ascent step on Phi (envelope gradient)
        step = 0.5
        while step > 1e-6:
            xn = x - step * g / max(1e-12, np.linalg.norm(g))
            xn /= np.linalg.norm(xn)
            fn = phi_and_grad(xn)[0]
            if fn < f:
                x = xn
                break
            step /= 2
        if step <= 1e-6:
            break
    f, g, rz, v = phi_and_grad(x)
    worst = max(worst, -f)
    print(f'  start {k} ({kind:8s}): Phi {hist[0]:+.6f} -> {-f:+.8f}   |r(z)| = {rz:.6f}, best slice {v:.6f}   '
          f'[{time.time() - t0:.0f}s]', flush=True)
print(f'max Phi found: {worst:+.8f}  ({"S_n REFUTED (numerically)" if worst > 1e-6 else "no violation"})')
