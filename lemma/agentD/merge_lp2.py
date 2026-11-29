"""Same as merge_lp.py but the cut is normalised by E_O |W O z|^4 (ratio objective),
so that the local search is scale-free."""
import numpy as np, itertools, sys
from scipy.optimize import minimize
from sector_lp import *
from merge_lp import twirl_coeffs_site, twirl_coeffs_pair, X1, Y1, I9

def unpack(params, n):
    k = n - 2
    Gs = [(params[18*s:18*s+9] + 1j*params[18*s+9:18*s+18]).reshape(3, 3) for s in range(k)]
    V = (params[18*k:18*k+27] + 1j*params[18*k+27:18*k+54]).reshape(3, 9)
    return Gs, V

def rows(params, n, C, RN):
    Gs, V = unpack(params, n)
    k = n - 2
    cs = {O: [twirl_coeffs_site(G, O1) for G in Gs] for O, O1 in [('X', X1), ('Y', Y1), ('I', I9)]}
    ps = {O: twirl_coeffs_pair(V, O1) for O, O1 in [('X', X1), ('Y', Y1), ('I', I9)]}
    idx = {cc: i for i, cc in enumerate(C)}
    out = {key: np.zeros(len(C)) for key in ['X', 'Y', 'I']}
    for tau in itertools.product(range(3), repeat=n):
        comp = (tau.count(0), tau.count(1), tau.count(2))
        for key in out:
            out[key][idx[comp]] += np.prod([cs[key][s][tau[s]] for s in range(k)]) * ps[key][tau[k], tau[k+1]]
    return {key: out[key] @ RN for key in out}

def run(n, rounds=30, restarts=20, seed=0):
    rng = np.random.default_rng(seed)
    C, RM, RN, m, obj = build(n)
    cuts = []
    npar = 18 * (n - 2) + 54
    for it in range(rounds):
        extra = None if not cuts else (-np.array(cuts), np.zeros(len(cuts)))
        _, res = solve(n, extra)
        p = res.x
        best = (np.inf, None)
        for sign in (-1, 1):
            def f(x):
                r = rows(x, n, C, RN)
                return ((r['X'] + sign * r['Y']) @ p) / (r['I'] @ p)
            for _ in range(restarts):
                sol = minimize(f, rng.standard_normal(npar), method='BFGS', options={'maxiter': 2000})
                if sol.fun < best[0]:
                    best = (sol.fun, (sol.x, sign))
        print('round', it, 'LP value %.6f' % res.fun, 'most violated normalised cut %.3e' % best[0], flush=True)
        if best[0] > -1e-7:
            break
        r = rows(best[1][0], n, C, RN)
        cuts.append(r['X'] + best[1][1] * r['Y'])
    return res

if __name__ == '__main__':
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
