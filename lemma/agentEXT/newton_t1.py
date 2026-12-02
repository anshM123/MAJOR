"""Critical points of the T1 ratio r(U) = -Q/sqrt(S S') of ANY Morse index: Newton iteration on grad r = 0
(pseudo-inverse step, gauge directions discarded) from random starts and partially ascended starts.
Each converged point (|grad| < 1e-9) is classified (value r, Hessian index, eps, product overlap, spectator size).
usage: newton_t1.py n d nstarts seed"""
import sys, os, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
n, d, nst, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
D = d ** n; om = om_c1(n); rng = np.random.default_rng(seed)
def rfun(x):
    S, S2, Q = SSQ_fast(frame_from(x, D), n, d, om); return -Q / torch.sqrt(S * S2 + 1e-300)
def grad(x):
    xt = torch.tensor(x, requires_grad=True); v = rfun(xt); g, = torch.autograd.grad(v, xt); return v.item(), g.numpy()
def hess(x):
    return torch.autograd.functional.hessian(rfun, torch.tensor(x), vectorize=True).numpy()
def canon(x):
    z = frame_from(torch.tensor(x), D).T.detach().numpy()
    return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
def newton(x, it=80):
    """Levenberg-Marquardt on grad r = 0 (Jacobian = Hessian); converges to critical points of any index."""
    x = canon(x); mu = 1e-2
    v, g = grad(x); gn = np.linalg.norm(g)
    for k in range(it):
        if gn < 1e-12: break
        H = hess(x); H = (H + H.T) / 2
        w, Vv = np.linalg.eigh(H)
        c = Vv.T @ g
        while True:
            step = -(Vv @ (w * c / (w * w + mu)))
            xn = canon(x + step); vn, gnv = grad(xn); gnn = np.linalg.norm(gnv)
            if gnn < gn:
                x, g, gn = xn, gnv, gnn; mu = max(mu / 4, 1e-14); break
            mu *= 8
            if mu > 1e8: return x
    return x


def index(x):
    H = hess(x); w = np.linalg.eigvalsh((H + H.T) / 2); s = 1e-7 * max(1, abs(w).max())
    return int((w > s).sum()), int((abs(w) <= s).sum()), int((w < -s).sum())
print(f'# n={n} d={d} seed={seed}', flush=True)
found = []
for s in range(nst):
    t0 = time.time()
    x0 = rng.standard_normal(4 * D)
    k = int(rng.choice([0, 0, 1, 2, 3, 5]))
    if k: x0 = minimize(lambda x: tuple(-np.array(grad(x), dtype=object)) if False else (-grad(x)[0], -grad(x)[1]), x0, jac=True,
                        method='L-BFGS-B', options={'maxiter': k}).x
    x = newton(x0)
    v, g = grad(x); gn = np.linalg.norm(g)
    if gn > 1e-9:
        print(f'{s:3d} no convergence (|g|={gn:.1e}, r={v:+.5f})', flush=True); continue
    U = frame_from(torch.tensor(x), D).detach()
    eps, _ = eps_plane(U, n, d); po = product_overlap(U, n, d, rng)
    sp = spectator_profile(U, n, d); big = max([popc(B) for B, val in sp.items() if val < 1e-6], default=0)
    S, S2, Q = SSQ(U, n, d, om)
    ip, iz, im = index(x)
    cls = 'P' if (eps < 1e-7 or po > 1 - 1e-7) else ('SPEC' if big > 0 else 'OUT')
    print(f'{s:3d} k={k:2d} r={v:+.10f} |g|={gn:.1e} index(asc/0/desc)={ip}/{iz}/{im} eps={eps:.3e} 1-po={1-po:.3e} '
          f'spect={big} S={S:.5f} S2={S2:.5f} class={cls} ({time.time()-t0:.0f}s)', flush=True)
    np.save(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', f'nt_n{n}_d{d}_s{seed}_{s}.npy'), x)
