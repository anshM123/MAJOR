"""Cutting-plane LP: degree-4 sector LP + induction cuts from EP_{n-1}
   Q^{-+}_{n-1}((G_1 (x) .. (x) G_{n-2} (x) V) z) >= 0   (V : C^9 -> C^3 merges the last two sites;
   slices V = I (x) phi^dag are included).  Ratio objective cut / E|Wz|^4 for the local search."""
import numpy as np, sys, time
from scipy.optimize import minimize
from sector_lp import build, solve
from fastcut import cut_value, cut_row_from, etensor

def run(n, rounds=25, restarts=12, seed=0, maxiter=600):
    rng = np.random.default_rng(seed)
    C, RM, RN, m, obj = build(n)
    cuts = []
    npar = 18 * (n - 2) + 54
    for it in range(rounds):
        extra = None if not cuts else (-np.array(cuts), np.zeros(len(cuts)))
        _, res = solve(n, extra)
        p = res.x
        Et = etensor(RN @ p, C, n)
        best = (np.inf, None)
        t0 = time.time()
        for sign in (-1, 1):
            def f(x):
                v, nr = cut_value(x, n, Et, sign)
                return v / nr
            for _ in range(restarts):
                sol = minimize(f, rng.standard_normal(npar), method='L-BFGS-B', options={'maxiter': maxiter})
                if sol.fun < best[0]:
                    best = (sol.fun, (sol.x, sign))
        print('n=%d round %d  LP value %.6f  most violated normalised cut %.3e (sign %+d)  [%.0fs]'
              % (n, it, res.fun, best[0], best[1][1], time.time() - t0), flush=True)
        if best[0] > -1e-7:
            break
        cuts.append(cut_row_from(best[1][0], n, best[1][1], C, RN))
    return res

if __name__ == '__main__':
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 4)
