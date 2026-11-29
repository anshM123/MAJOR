"""Extra: adversarial search for D>0 restricted to the critical regime
(r(C) <= tau and nu3 >= delta on every rho_i, sigma_i), via penalised hill-climbing
starting from test-2 near-minimisers. Args: k delta tau nstarts iters [gamma]
(gamma: optional penalty keeping the gap nu2-nu3 of every rho_i, sigma_i >= gamma, so P,Q are well defined)"""
import numpy as np, json, sys, glob, time
from core import *

def score(x, k, delta, tau, lam=1e3, gamma=0.0):
    F, A = unpack(x, k)
    try:
        D, r0, ri, eigs = D_val(F, A, k, return_all=True)
    except np.linalg.LinAlgError:
        return -np.inf, None
    if not np.isfinite(D):
        return -np.inf, None
    nu3 = min(min(wr[0], wc[0]) for wr, wc in eigs)
    gap = min(min(wr[1] - wr[0], wc[1] - wc[0]) for wr, wc in eigs)
    pen = lam * (max(0, r0 - tau) ** 2 + max(0, delta - nu3) ** 2 + max(0, gamma - gap) ** 2)
    return D - pen, (D, r0, nu3, gap)

k = int(sys.argv[1]); delta = float(sys.argv[2]); tau = float(sys.argv[3]); n = int(sys.argv[4]); iters = int(sys.argv[5]); gamma = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
GTAG = f'_gap{gamma}' if gamma > 0 else ''
files = sorted(glob.glob(f't2out/test2_min_k{k}_d{delta}_s*.npz'))[:n]
out = []; best = None
for s, fn in enumerate(files):
    rng = np.random.default_rng(900 + s)
    z = np.load(fn); x = pack(z['F'], z['A']); x /= np.linalg.norm(x)
    f, info = score(x, k, delta, tau, gamma=gamma); f0 = info; sig = 0.02
    for t in range(iters):
        y = x + sig * rng.standard_normal(x.size) / np.sqrt(x.size); y /= np.linalg.norm(y)
        g, inf2 = score(y, k, delta, tau, gamma=gamma)
        if g > f:
            x, f, info = y, g, inf2; sig *= 1.5
        else:
            sig *= 0.97
        sig = min(max(sig, 1e-5), 0.5)
    d = dict(k=k, delta=delta, tau=tau, start=fn, D_start=f0[0], D=info[0], r=info[1], nu3min=info[2], gap=info[3], score=f)
    print(json.dumps(d), flush=True); out.append(d)
    if best is None or info[0] > best[0]:
        best = (info[0], x)
json.dump(out, open(f'test4_results_k{k}_d{delta}_tau{tau}{GTAG}.json', 'w'), indent=1)
F, A = unpack(best[1], k)
np.savez(f't2out/test4_best_k{k}_d{delta}_tau{tau}{GTAG}.npz', F=F, A=A, D=best[0])
