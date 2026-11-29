"""Degree-4 LP + induction cuts from EP_{n-1} on merged / filtered vectors.

Valid (non-SOS) constraints, given EP_{n-1}:
   Q_{n-1}( (G_1 (x) ... (x) G_{n-2} (x) V) z ) >= 0      (skew target at n-1)
   Q^+_{n-1}( same )                         >= 0      (projector form at n-1)
for all complex G_s (3x3) and V : C^9 -> C^3 merging the last two sites
(V = I (x) phi^dag is a slice).  In two-replica form
   2^n Q^{-+}_{n-1}(y) = <yy| X^{(x)(n-1)} -+ Y^{(x)(n-1)} |yy>,  X = 2F - I, Y = 2D - I.
After the O(3)^n twirl each cut is linear in e = N^{(x)n} p.  Cutting planes: minimise the
cut over (G, V) at the current LP point, add it, repeat."""
import numpy as np, itertools, sys
from scipy.optimize import minimize
from sector_lp import *
from lib import I9, F9, D9, E0, E1, E2

Es = [E0, E1, E2]
trE = np.array([1., 3., 5.])
X1 = 2 * F9 - I9
Y1 = 2 * D9 - I9

def twirl_coeffs_site(G, O):
    """c_j = Tr[E_j (G(x)G)^dag O (G(x)G)] / Tr E_j  for one site (G 3x3)."""
    GG = np.kron(G, G)
    W = GG.conj().T @ O @ GG
    return np.array([np.real(np.trace(Es[j] @ W)) / trE[j] for j in range(3)])

# E_sigma on two sites (s3,s4) in index order (a3,b3,a4,b4) ; V(x)V acts on (a3 a4),(b3 b4)
def Epair(s3, s4):
    E = np.kron(Es[s3], Es[s4]).reshape(3, 3, 3, 3, 3, 3, 3, 3)  # (a3 b3 a4 b4 , a3' b3' a4' b4')
    # reorder to (a3 a4 b3 b4 , ...)
    E = E.transpose(0, 2, 1, 3, 4, 6, 5, 7).reshape(81, 81)
    return E

EP = {(i, j): Epair(i, j) for i in range(3) for j in range(3)}

def twirl_coeffs_pair(V, O):
    VV = np.kron(V, V)  # 9 x 81 ; acts (a3 a4)(b3 b4) -> (k l)
    W = VV.conj().T @ O @ VV
    return np.array([[np.real(np.trace(EP[(i, j)] @ W)) / (trE[i] * trE[j]) for j in range(3)]
                     for i in range(3)])

def cut_coeffs(params, n, sign):
    """coefficient c_tau with  cut value = sum_tau c_tau e_tau  (tau in {0,1,2}^n)."""
    k = n - 2
    Gs = [params[18 * s:18 * s + 9] + 1j * params[18 * s + 9:18 * s + 18] for s in range(k)]
    Gs = [g.reshape(3, 3) / np.linalg.norm(g) for g in Gs]
    v = params[18 * k:18 * k + 27] + 1j * params[18 * k + 27:18 * k + 54]
    V = v.reshape(3, 9) / np.linalg.norm(v)
    cX = [twirl_coeffs_site(G, X1) for G in Gs]; cY = [twirl_coeffs_site(G, Y1) for G in Gs]
    pX = twirl_coeffs_pair(V, X1); pY = twirl_coeffs_pair(V, Y1)
    c = {}
    for tau in itertools.product(range(3), repeat=n):
        a = np.prod([cX[s][tau[s]] for s in range(k)]) * pX[tau[k], tau[k + 1]]
        b = np.prod([cY[s][tau[s]] for s in range(k)]) * pY[tau[k], tau[k + 1]]
        c[tau] = (a + sign * b) / 2 ** n
    return c

def cut_row(params, n, sign, C, RN):
    c = cut_coeffs(params, n, sign)
    idx = {cc: i for i, cc in enumerate(C)}
    row_e = np.zeros(len(C))
    for tau, val in c.items():
        comp = (tau.count(0), tau.count(1), tau.count(2))
        row_e[idx[comp]] += val
    return row_e @ RN   # linear in p

def run(n, rounds=40, restarts=30, seed=0, signs=(-1, +1)):
    rng = np.random.default_rng(seed)
    C, RM, RN, m, obj = build(n)
    rows = []
    npar = 18 * (n - 2) + 54
    for it in range(rounds):
        extra = None if not rows else (-np.array(rows), np.zeros(len(rows)))
        _, res = solve(n, extra)
        p = res.x
        best = (0, None)
        for sign in signs:
            f = lambda x: cut_row(x, n, sign, C, RN) @ p
            for r in range(restarts):
                x0 = rng.standard_normal(npar)
                sol = minimize(f, x0, method='BFGS', options={'maxiter': 400})
                if sol.fun < best[0]:
                    best = (sol.fun, (sol.x, sign))
        print('round', it, 'LP value', res.fun, 'most violated cut', best[0], flush=True)
        if best[1] is None or best[0] > -1e-9:
            break
        rows.append(cut_row(best[1][0], n, best[1][1], C, RN))
    return res

if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    run(n)
