"""T1 ratio functional r(U) = -Q/sqrt(S S') on orthonormal 2-frames (agentSHD Cor 2.2: T1 <=> r <= 1).
Mode 'max': maximise r from random starts (local maxima).  Mode 'crit': minimise |grad r|^2 (all critical points).
Every converged point is classified: eps = min_{u in span} <uu|Ahat|uu> (0 <=> product vector in span, OVR),
po = max_pi ||P pi||^2 (alternating; 1 <=> product vector), spectator = largest B with span = plane (x) phi_B.
usage: crit_t1.py n d mode nstarts seed"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
n, d, mode, nst, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
D = d ** n; om = om_c1(n)
rng = np.random.default_rng(seed)
def negr(x):
    U = frame_from(x, D)
    S, S2, Q = SSQ(U, n, d, om)
    return Q / torch.sqrt(S * S2 + 1e-30)
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = negr(xt); g, = torch.autograd.grad(v, xt)
    return v.item(), g.numpy().copy()
def gnorm2(x):
    xt = torch.tensor(x, requires_grad=True); v = negr(xt)
    g, = torch.autograd.grad(v, xt, create_graph=True)
    return (g * g).sum()
def fg2(x):
    xt = torch.tensor(x, requires_grad=True)
    v = negr(xt); g, = torch.autograd.grad(v, xt, create_graph=True); G = (g * g).sum()
    h, = torch.autograd.grad(G, xt)
    return G.item(), h.numpy().copy()
def canon(x):
    U = frame_from(torch.tensor(x), D)
    z = U.T.detach().numpy()
    return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
GH = [r_ghz(m, n, d) for m in range(2, n + 1)]
print(f'# n={n} d={d} mode={mode} seed={seed}  r_GHZ(m), m=2..n: ' + ' '.join(f'{v:.6f}' for v in GH), flush=True)
rows = []
for s in range(nst):
    x0 = rng.standard_normal(4 * D)
    t0 = time.time()
    if mode == 'max':
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12, 'maxcor': 30})
        x = canon(res.x)
        res = minimize(fg, x, jac=True, method='BFGS', options={'maxiter': 3000, 'gtol': 1e-11})
    else:
        # start from a partial ascent so that we land near non-trivial critical points, then minimise |grad|^2
        k = 0 if mode == 'crit0' else int(rng.integers(0, 60))
        if k: x0 = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': k}).x
        res = minimize(fg2, canon(x0), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-30, 'gtol': 1e-14})
    x = canon(res.x)
    v, g = fg(x); gn = np.linalg.norm(g)
    U = frame_from(torch.tensor(x), D).detach()
    eps, _ = eps_plane(U, n, d)
    po = product_overlap(U, n, d, rng)
    sp = spectator_profile(U, n, d)
    Bs = [B for B, val in sp.items() if val < 1e-6]
    big = max([popc(B) for B in Bs], default=0)
    S, S2, Q = SSQ(U, n, d, om)
    cls = 'P' if (eps < 1e-7 or po > 1 - 1e-7) else ('SPEC' if big > 0 else 'OUT')
    rows.append((-v, gn, eps, po, big, cls))
    print(f'{s:3d} r={-v:+.8f} |g|={gn:.1e} eps={eps:.2e} 1-po={1-po:.2e} spect={big} S={S:.4f} S2={S2:.4f} class={cls}  ({time.time()-t0:.0f}s)', flush=True)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', f't1_{mode}_n{n}_d{d}_s{seed}_{s}.npy'), x)
print('# summary: classes', {c: sum(1 for r in rows if r[5] == c) for c in ('P', 'SPEC', 'OUT')},
      ' max r =', max(r[0] for r in rows), ' crit (|g|<1e-6):', sum(1 for r in rows if r[1] < 1e-6))
