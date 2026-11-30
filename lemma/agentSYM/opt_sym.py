"""Minimise q_{n,s}(C)/||C||^2 over rank-2 C = Y Z^dag in End(Sym^n C^d) (float, L-BFGS), many seeded restarts.
usage: python opt_sym.py n s nstarts seed [d] [maxiter]
Writes best C to best_n{n}_s{s}_d{d}.npy and prints per-start values plus structure diagnostics of the best point."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np, math
from scipy.optimize import minimize
from multiprocessing import Pool
from sym_core import basis, q_grad, q_grad_ld
from fractions import Fraction
LD = os.environ.get('LD', '0') == '1'
SFR = Fraction(sys.argv[2])

n = int(sys.argv[1]); s = float(eval(sys.argv[2])); NS = int(sys.argv[3]); SEED = int(sys.argv[4])
d = int(sys.argv[5]) if len(sys.argv) > 5 else 3
MAXIT = int(sys.argv[6]) if len(sys.argv) > 6 else 3000
B = basis(n, d); D = len(B); pos = {t: i for i, t in enumerate(B)}


def f(x):
    Y = (x[:2 * D] + 1j * x[2 * D:4 * D]).reshape(D, 2); Z = (x[4 * D:6 * D] + 1j * x[6 * D:]).reshape(D, 2)
    C = Y @ Z.conj().T; nn = np.vdot(C, C).real
    if LD:
        q, G = q_grad_ld(C, n, SFR, d); q = float(q); G = G.astype(complex)
    else:
        q, G = q_grad(C, n, s, d)
    val = q / nn; Gc = (G - val * C) / nn
    GY = Gc @ Z; GZ = Gc.conj().T @ Y
    return val, 2 * np.concatenate([GY.real.ravel(), GY.imag.ravel(), GZ.real.ravel(), GZ.imag.ravel()])


def pack(Y, Z): return np.concatenate([Y.real.ravel(), Y.imag.ravel(), Z.real.ravel(), Z.imag.ravel()])


def cg(rng, *shape): return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


def occ(a, b, c=0):
    return pos[(a, b, c)] if d == 3 else pos[(a, b)]


def start(kind, rng):
    Y = np.zeros((D, 2), complex); Z = np.zeros((D, 2), complex)
    eps = 10 ** rng.uniform(-3, -1)
    if kind == 'rand':
        return pack(cg(rng, D, 2), cg(rng, D, 2))
    if kind == 'qubit':          # Sym^n(span{e0,e1}) + leakage
        qb = [i for i, t in enumerate(B) if d == 2 or t[2] == 0]
        Y[qb] = cg(rng, len(qb), 2); Z[qb] = cg(rng, len(qb), 2)
    elif kind == 'zero':         # near |0^n><0^n| - (-1)^n |1^n><1^n|
        Y[occ(n, 0), 0] = 1; Z[occ(n, 0), 0] = 1; Y[occ(0, n), 1] = 1; Z[occ(0, n), 1] = -(-1) ** n
    elif kind == 'dplane':       # UA anchor-free Dicke planes span{D(n,a),D(n,b)}, co-range a Dicke plane / same plane
        a, b = rng.choice([(n // 3, 2 * n // 3), (n // 2, n // 2 + 1), (n // 2 - 1, n // 2 + 1), (n // 4, 3 * n // 4)])
        Y[occ(n - a, a), 0] = 1; Y[occ(n - b, b), 1] = 1
        if rng.random() < 0.5:
            Z[occ(n - a, a), 0] = 1; Z[occ(n - b, b), 1] = rng.choice([1, -1])
        else:
            Z[:, :] = cg(rng, D, 2)
    elif kind == 'qdicke':       # random qutrit Dicke pairs
        ks = rng.choice(D, 4, replace=False)
        Y[ks[0], 0] = 1; Y[ks[1], 1] = 1; Z[ks[2], 0] = 1; Z[ks[3], 1] = 1
    elif kind == 'ghz':          # GHZ_3 / GHZ_2 type
        if d == 3:
            Y[occ(n, 0, 0), 0] = 1; Y[occ(0, n, 0), 0] = 1; Y[occ(0, 0, n), 1] = 1
            Z[occ(n, 0, 0), 0] = 1; Z[occ(0, 0, n), 1] = 1; Z[occ(0, n, 0), 1] = rng.choice([1, -1])
        else:
            Y[occ(n, 0), 0] = 1; Y[occ(0, n), 1] = 1; Z[occ(n, 0), 0] = 1; Z[occ(0, n), 1] = 1
    elif kind == 'coh':          # coherent (product) vectors u^{(x)n}
        for col in range(2):
            for M, sgn in ((Y, 1), (Z, 1)):
                u = cg(rng, d); u /= np.linalg.norm(u)
                from math import factorial, sqrt
                v = np.array([sqrt(factorial(n) // math.prod(factorial(x) for x in t)) * np.prod(u ** np.array(t))
                              for t in B])
                M[:, col] = v
    Y += eps * cg(rng, D, 2); Z += eps * cg(rng, D, 2)
    return pack(Y, Z)


KINDS = ['rand', 'qubit', 'zero', 'dplane', 'qdicke', 'ghz', 'coh']


def run(i):
    rng = np.random.default_rng([SEED, i])
    kind = KINDS[i % len(KINDS)]
    r = minimize(f, start(kind, rng), jac=True, method='L-BFGS-B',
                 options={'maxiter': MAXIT, 'gtol': 1e-13, 'ftol': 1e-16, 'maxcor': 30})
    return r.fun, kind, r.nit, r.x


if __name__ == '__main__':
    with Pool(4) as p:
        res = p.map(run, range(NS))
    for i, (v, kind, nit, x) in enumerate(res):
        print(f"n={n} d={d} s={s} start {i:3d} ({kind:6s}): q/||C||^2 = {v:+.6e}  its {nit}", flush=True)
    best = min(res, key=lambda r: r[0])
    x = best[3]
    Y = (x[:2 * D] + 1j * x[2 * D:4 * D]).reshape(D, 2); Z = (x[4 * D:6 * D] + 1j * x[6 * D:]).reshape(D, 2)
    C = Y @ Z.conj().T; C /= np.linalg.norm(C)
    np.save(f"best{'LD' if LD else ''}_n{n}_s{sys.argv[2].replace('/', 'o')}_d{d}.npy", C)
    # diagnostics: singular values; one-site marginal of (P_ran + P_co)/4; weight on best qubit Sym^n(K)
    U, sv, Vh = np.linalg.svd(C); sv = sv[:2]
    print(f"BEST n={n} d={d} s={s}: {best[0]:+.6e} ({best[1]}); singular values {sv/np.linalg.norm(sv)}")
    if d == 3:
        # one-site reduced state of the normalised projector onto range (+ co-range): rho_1[i,j] = sum <a+e_j... >/n
        from sym_core import ann
        def marg(v):
            av = [a @ v for a, aT in ann(n, 3)]
            return np.array([[np.vdot(av[i], av[j]) for j in range(3)] for i in range(3)]) / n
        rho = sum(marg(U[:, a]) for a in range(2)) + sum(marg(Vh[a].conj()) for a in range(2))
        rho = (rho + rho.conj().T) / 8
        rho *= 1 / np.trace(rho).real
        print(f"   one-site marginal spectrum of (P_ran+P_co)/4: {np.sort(np.linalg.eigvalsh(rho))[::-1]}")
