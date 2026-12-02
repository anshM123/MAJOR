"""AH_tw ratio R(U,V) = -g(A)/(2 t B_t) on pairs of orthonormal 2-frames (agentOVR Prop 0: AH_tw <=> R <= 1).
Maximise R from random starts; classify each converged point:
  eps = min_{u in span U, v in span V} <uv|Ahat|uv>   (0 <=> anchored: common product vector, OVR Thm 1)
  cut = largest |B| with BOTH spans of the form plane (x) phi_B, plane (x) chi_B   (product cut, TWB/SLT)
usage: crit_ah.py n d nstarts seed [t]"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
n, d, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
t = float(sys.argv[5]) if len(sys.argv) > 5 else T23
D = d ** n
rng = np.random.default_rng(seed)
def frames(x):
    U = frame_from(x[:4 * D], D); V = frame_from(x[4 * D:], D); return U, V
def negR(x):
    U, V = frames(x)
    A, Bt, _, _ = ah_parts(U, V, n, d, t)
    return gtorch(A) / (2 * t * Bt)
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = negR(xt); g, = torch.autograd.grad(v, xt)
    return v.item(), np.nan_to_num(g.numpy().copy())
def canon(x):
    U, V = frames(torch.tensor(x))
    out = []
    for W in (U, V):
        z = W.T.detach().numpy(); out.append(np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
    return np.concatenate(out)
print(f'# AH_tw ratio, n={n} d={d} t={t:.4f} seed={seed}', flush=True)
rows = []
for s in range(nst):
    t0 = time.time()
    x0 = rng.standard_normal(8 * D)
    res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12, 'maxcor': 30})
    x = canon(res.x)
    res = minimize(fg, x, jac=True, method='BFGS', options={'maxiter': 2000, 'gtol': 1e-11})
    x = canon(res.x)
    v, g = fg(x); gn = np.linalg.norm(g)
    U, V = [W.detach() for W in frames(torch.tensor(x))]
    eps = eps_pair(U, V, n, d, t)
    cu, cv = spectator_profile(U, n, d), spectator_profile(V, n, d)
    Bs = [B for B in cu if cu[B] < 1e-6 and cv[B] < 1e-6]
    big = max([popc(B) for B in Bs], default=0)
    A, Bt, _, _ = ah_parts(U, V, n, d, t)
    ov = abs(np.linalg.svd((U.conj() @ V.T).numpy(), compute_uv=False))
    cls = 'ANCH' if eps < 1e-7 else ('CUT' if big > 0 else 'OUT')
    rows.append((-v, gn, eps, big, cls))
    print(f'{s:3d} R={-v:+.8f} |g|={gn:.1e} eps={eps:.2e} cut={big} Bt={Bt.item():.4f} cos(U,V)={ov[0]:.3f},{ov[1]:.3f} class={cls} ({time.time()-t0:.0f}s)', flush=True)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', f'ah_n{n}_d{d}_s{seed}_{s}.npy'), x)
print('# summary: classes', {c: sum(1 for r in rows if r[4] == c) for c in ('ANCH', 'CUT', 'OUT')}, ' max R =', max(r[0] for r in rows))
