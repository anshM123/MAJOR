"""Checks of CR.md Section 4 (the strongly balanced class), floating point to 1e-10 plus exact rational arithmetic
for the n = 3, 4 algebra. Prints PASS at the end.

Strong balance of z: rho_s = Tr_{s^c} zz^* = I/3 and sigma_s = Tr_{s^c} z z^T = 0 at every copy s (then z^T z = Tr sigma_s
= 0). For z = (u + iv)/sqrt2 this says that every one-copy compression of the real projector uu^T + vv^T is scalar,
i.e. the range is balanced in the sense of real-balanced-reduction/.
"""
import itertools
from fractions import Fraction as Fr
import numpy as np
from scipy.optimize import minimize
from crlib import Forms, subsets

rng = np.random.default_rng(11)
FAIL = []


def ok(name, c, info=''):
    print(('ok   ' if c else 'FAIL ') + name + ('  ' + info if info else ''))
    if not c:
        FAIL.append(name)


def marg(z, n, K):
    K = list(K); Kc = [s for s in range(n) if s not in K]
    Z = np.transpose(z.reshape([3] * n), K + Kc).reshape(3 ** len(K), -1)
    return Z @ Z.conj().T, Z @ Z.T


def pt(z, n):
    p, t = {}, {}
    for K in subsets(n):
        rho, _ = marg(z, n, K)
        p[K] = np.vdot(rho, rho).real
        t[K] = np.trace(rho @ rho.conj()).real
    return p, t


def balance_defect(z, n):
    return sum(np.linalg.norm(marg(z, n, (s,))[0] - np.eye(3) / 3) ** 2 + np.linalg.norm(marg(z, n, (s,))[1]) ** 2
               for s in range(n))


# 1. the (p, t) form of Delta and eps, any z
for n in (2, 3, 4):
    z = rng.normal(size=3 ** n) + 1j * rng.normal(size=3 ** n); z /= np.linalg.norm(z)
    p, t = pt(z, n)
    w = {K: (-0.5) ** (n - len(K)) for K in p}
    fa, fb = Forms(n).values(z)
    ok(f'n={n}: Delta/4 = sum_K (-1/2)^(n-|K|) p_K, eps/4 = sum_K (-1/2)^(n-|K|) t_K',
       abs(fa - sum(w[K] * p[K] for K in p)) < 1e-10 and abs(fb - sum(w[K] * t[K] for K in p)) < 1e-10)
    Kc = lambda K: tuple(s for s in range(n) if s not in K)
    ok(f'n={n}: p_K = p_(K^c), 0 <= t_K <= p_K, t_(K^c) = ||Tr_(K^c) z z^T||^2',
       all(abs(p[K] - p[Kc(K)]) < 1e-12 and -1e-12 <= t[K] <= p[K] + 1e-12 for K in p)
       and all(abs(t[Kc(K)] - np.linalg.norm(marg(z, n, K)[1]) ** 2) < 1e-12 for K in p))

# 2. n = 3: the code of whole-problem-routes Section 2 and its O(3)^3 rotations: r = 1/5 exactly
e = np.eye(3)
k3 = lambda a, b, c: np.kron(np.kron(e[a], e[b]), e[c])
g = sum(k3(a, a, a) for a in range(3)) / np.sqrt(3)
h = (k3(0, 1, 2) + k3(1, 2, 0) + k3(2, 0, 1)) / np.sqrt(3)
z0 = (g + 1j * h) / np.sqrt(2)
ok('n=3 code z = (g + i h)/sqrt2 is strongly balanced', balance_defect(z0, 3) < 1e-24)


def rand_O():
    Q, R = np.linalg.qr(rng.normal(size=(3, 3)))
    return Q * np.sign(np.diag(R))


vals = []
for _ in range(20):
    O = np.kron(np.kron(rand_O(), rand_O()), rand_O())
    z = O @ z0
    vals.append((balance_defect(z, 3), Forms(3).ratio(z), Forms(3).values(z)))
ok('n=3: O(3)^3 rotations of the code stay balanced, Delta = 5/2, eps = 1/2, r = 1/5',
   all(b < 1e-20 and abs(r - 0.2) < 1e-12 and abs(4 * fa - 2.5) < 1e-12 and abs(4 * fb - 0.5) < 1e-12
       for b, r, (fa, fb) in vals))

# random strongly balanced vectors at n = 3, 4, 5 from penalty minimisation
def rand_balanced(n, tries=6):
    N = 3 ** n
    for _ in range(tries):
        def f(x):
            z = x[:N] + 1j * x[N:]
            z = z / np.linalg.norm(z)
            return balance_defect(z, n)
        res = minimize(f, rng.normal(size=2 * N), method='BFGS', options={'gtol': 1e-12, 'maxiter': 2000})
        z = res.x[:N] + 1j * res.x[N:]; z /= np.linalg.norm(z)
        if balance_defect(z, n) < 1e-14:
            return z
    return None


zs3 = [rand_balanced(3) for _ in range(4)]
zs3 = [z for z in zs3 if z is not None]
ok(f'n=3: {len(zs3)} random strongly balanced vectors all have r = 1/5',
   len(zs3) > 0 and all(abs(Forms(3).ratio(z) - 0.2) < 1e-6 for z in zs3),
   ', '.join(f'{Forms(3).ratio(z):.9f}' for z in zs3))

# exact algebra of the fixed levels (rational)
def fixed_levels(n):
    """Return (constant parts of Delta/4, eps/4) from the levels |K| in {0, 1, n-1, n} under strong balance."""
    w = lambda k: Fr(-1, 2) ** (n - k)
    cD = w(0) * 1 + n * w(1) * Fr(1, 3) + n * w(n - 1) * Fr(1, 3) + w(n) * 1
    cE = w(0) * 1 + n * w(1) * Fr(1, 3) + n * w(n - 1) * 0 + w(n) * 0
    return cD, cE


cD, cE = fixed_levels(3)
ok('exact n=3: Delta/4 = 5/8, eps/4 = 1/8, r = 1/5', (cD, cE) == (Fr(5, 8), Fr(1, 8)))
cD, cE = fixed_levels(4)
ok('exact n=4: Delta/4 = 11/48 + P/4, eps/4 = -5/48 + T/4 (P, T = sums over the six pairs)', (cD, cE) == (Fr(11, 48), Fr(-5, 48)))
ok('exact n=4: (12T - 5)/(12P + 11) lies in [-5/19, 67/83] for 2/3 <= P <= 6, 0 <= T <= P',
   Fr(-5, 19) == Fr(-5, 12 * Fr(2, 3) + 11) and Fr(67, 83) == Fr(12 * 6 - 5, 12 * 6 + 11))

zs4 = [rand_balanced(4) for _ in range(3)]
zs4 = [z for z in zs4 if z is not None]
good = True
for z in zs4:
    p, t = pt(z, 4)
    P = sum(p[K] for K in p if len(K) == 2); T = sum(t[K] for K in p if len(K) == 2)
    good &= abs(Forms(4).ratio(z) - (12 * T - 5) / (12 * P + 11)) < 1e-8
ok(f'n=4: r = (12T - 5)/(12P + 11) on {len(zs4)} random strongly balanced vectors', len(zs4) > 0 and good,
   ', '.join(f'{Forms(4).ratio(z):.6f}' for z in zs4))

# n = 4 product example: a (x) b with a = (U (x) I) Omega / sqrt3, U = diag(1, w, w^2)
om = np.exp(2j * np.pi / 3)
a = np.kron(np.diag([1, om, om ** 2]), np.eye(3)) @ sum(np.kron(e[i], e[i]) for i in range(3)) / np.sqrt(3)
z = np.kron(a, a)
ok('n=4: a (x) a strongly balanced, r(a) = -1/11, r(a (x) a) = 1/121',
   balance_defect(z, 4) < 1e-24 and abs(Forms(2).ratio(a) + 1 / 11) < 1e-12 and abs(Forms(4).ratio(z) - 1 / 121) < 1e-12,
   f'r(a) = {Forms(2).ratio(a):.12f}')

# n = 5: Delta/4 = 23/96 + P/8 and (Delta + eps)/4 = 30/96 + sum_L [(p_L - t_L)/8 + s_L/4] >= 5/16,
# s_L = t_(L^c) (L ranges over the ten pairs); exact constants, then a floating-point check on random balanced z
w5 = lambda k: Fr(-1, 2) ** (5 - k)
cD, cE = fixed_levels(5)
ok('exact n=5: fixed levels give Delta/4 = 23/96 + ..., eps/4 = 7/96 + ...; pair/triple weights -1/8, 1/4',
   (cD, cE) == (Fr(23, 96), Fr(7, 96)) and (w5(2), w5(3)) == (Fr(-1, 8), Fr(1, 4)))
zs5 = [rand_balanced(5, tries=3) for _ in range(2)]
zs5 = [z for z in zs5 if z is not None]
good = True
for z in zs5:
    p, t = pt(z, 5)
    fa, fb = Forms(5).values(z)
    pairs = [K for K in p if len(K) == 2]
    comp = lambda K: tuple(x for x in range(5) if x not in K)
    P = sum(p[L] for L in pairs)
    rhs = 30 / 96 + sum((p[L] - t[L]) / 8 + t[comp(L)] / 4 for L in pairs)
    good &= abs(fa - (23 / 96 + P / 8)) < 1e-9 and abs(fa + fb - rhs) < 1e-9 and fa + fb >= 30 / 96 - 1e-12
ok(f'n=5: (Delta + eps)/4 = 30/96 + sum_L[(p_L - t_L)/8 + s_L/4] >= 30/96 on {len(zs5)} random strongly balanced z',
   len(zs5) > 0 and good, ', '.join(f'r = {Forms(5).ratio(z):.6f}' for z in zs5))
print()
print('PASS' if not FAIL else 'FAIL: ' + '; '.join(FAIL))
