import numpy as np, time, json, sys
from scipy.optimize import minimize
from core import *

def Dx(x, k):
    F, A = unpack(x, k)
    try:
        d = D_val(F, A, k)
    except np.linalg.LinAlgError:
        return -np.inf
    return d if np.isfinite(d) else -np.inf

GAMMA = 0.05

def Dx_gap(x, k):
    """D minus a penalty forcing eigen-gap nu2-nu3 >= GAMMA on every rho_i, sigma_i."""
    F, A = unpack(x, k)
    try:
        d, r0, ri, eigs = D_val(F, A, k, return_all=True)
    except np.linalg.LinAlgError:
        return -np.inf
    gap = min(min(wr[1] - wr[0], wc[1] - wc[0]) for wr, wc in eigs)
    return d - 1e3 * max(0, GAMMA - gap) ** 2 if np.isfinite(d) else -np.inf

def normalize(x):
    return x / np.linalg.norm(x)

def hill(k, seed, iters, fun=None):
    fun = fun or Dx
    rng = np.random.default_rng(seed)
    x = normalize(pack(*rand_FA(k, rng)))
    f = fun(x, k); sig = 0.05; f0 = f
    for t in range(iters):
        y = normalize(x + sig * rng.standard_normal(x.size) / np.sqrt(x.size) * 3)
        g = fun(y, k)
        if g > f:
            x, f = y, g; sig *= 1.5
        else:
            sig *= 0.97
        sig = min(max(sig, 1e-4), 1.0)
    return f0, f, x

def nm(k, seed, maxfev):
    rng = np.random.default_rng(seed)
    x0 = normalize(pack(*rand_FA(k, rng)))
    f0 = Dx(x0, k)
    res = minimize(lambda x: -Dx(normalize(x), k), x0, method='Nelder-Mead',
                   options=dict(maxfev=maxfev, maxiter=maxfev, xatol=1e-10, fatol=1e-13, adaptive=True))
    return f0, -res.fun, normalize(res.x)

if __name__ == '__main__':
    k = int(sys.argv[1]); method = sys.argv[2]; n = int(sys.argv[3]); budget = int(sys.argv[4])
    out = []; best = (-np.inf, None)
    for s in range(n):
        t = time.time()
        f0, f, x = (hill(k, 7000 + 100 * k + s, budget, Dx_gap) if method == 'hillgap' else
                     (hill if method == 'hill' else nm)(k, 7000 + 100 * k + s, budget))
        F, A = unpack(x, k)
        D, r0, ri, eigs = D_val(F, A, k, return_all=True)
        nu3 = min(min(wr[0], wc[0]) for wr, wc in eigs)
        gap = min(min(wr[1] - wr[0], wc[1] - wc[0]) for wr, wc in eigs)
        d = dict(gap=gap, k=k, method=method, start=s, D_start=f0, D_final=D, r=r0, r_i=list(ri), nu3min=nu3, time=time.time() - t)
        print(json.dumps(d), flush=True); out.append(d)
        if D > best[0]:
            best = (D, x)
    F, A = unpack(best[1], k)
    D, r0, ri, eigs = D_val(F, A, k, return_all=True)
    np.savez(f'counterexample_test3_k{k}_{method}.npz', F=F, A=A, C=F @ A.conj().T, k=k, D=D, r=r0, r_i=np.array(ri))
    json.dump(out, open(f'test3_results_k{k}_{method}.json', 'w'), indent=1)
