"""z-picture channels of G's letter identity: 2^{n+2}Q_{n+1} = T0 - T1 + T2,
T0=<xi0|X^n-5Y^n|xi0>, T1=<xi1|3X^n-Y^n|xi1>, T2=<xi2|X^n+Y^n|xi2>. Minimise each / |z|^4 over isotropic z."""
import numpy as np, sys
from scipy.optimize import minimize
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import Q_def
n = int(sys.argv[1]); N = n + 1
I9 = np.eye(9); F = np.zeros((9, 9))
for a in range(3):
    for b in range(3): F[a * 3 + b, b * 3 + a] = 1
Om = np.eye(3).ravel(); D = np.outer(Om, Om)
E = [D / 3, (I9 - F) / 2, (I9 + F) / 2 - D / 3]
X = 2 * F - I9; Y = 2 * D - I9
def tp(M, k):
    out = np.ones((1, 1))
    for _ in range(k): out = np.kron(out, M)
    return out
Xn, Yn = tp(X, n), tp(Y, n)
ops = [Xn - 5 * Yn, 3 * Xn - Yn, Xn + Yn]
def zz_of(z):
    T = z.reshape([3] * N)
    return np.einsum(T, list(range(0, 2 * N, 2)), T, list(range(1, 2 * N, 2))).ravel()
def Ts(z):
    zz = zz_of(z).reshape(9 ** n, 9)
    out = []
    for j in range(3):
        xi = zz @ E[j].T
        out.append(np.real(np.vdot(xi, ops[j] @ xi)))
    return np.array(out)
def iso(p):
    u, v = p[:3 ** N], p[3 ** N:]
    G = np.array([[u @ u, u @ v], [u @ v, v @ v]]); w, U = np.linalg.eigh(G); Gm = U @ np.diag(w ** -0.5) @ U.T
    z = (Gm[0, 0] * u + Gm[0, 1] * v) + 1j * (Gm[1, 0] * u + Gm[1, 1] * v)
    return z / np.linalg.norm(z)
rng = np.random.default_rng(0)
z = iso(rng.standard_normal(2 * 3 ** N)); t = Ts(z)
print('identity check:', t[0] - t[1] + t[2], 2 ** (n + 2) * Q_def(z, N))
for j, name in enumerate(['T0', 'T1', 'T2']):
    best = np.inf
    for s in range(6 if n < 3 else 2):
        r = minimize(lambda p: Ts(iso(p))[j], rng.standard_normal(2 * 3 ** N), method='BFGS', options={'maxiter': 400 if n < 3 else 150})
        best = min(best, r.fun)
    print(f'n={n} min {name}/|z|^4 over isotropic z (n+1={N} sites): {best:+.5f}', flush=True)
