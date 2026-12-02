"""n = 4, (D1,D2): the symmetric ascents of unstable.py stop at r = 0.7508975 (OUT) and r = 3/4 (SPEC).  Check these endpoints:
gradient, Hessian index, and whether a small random kick followed by ascent leaves them (i.e. they are saddles, not maxima)."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
from scipy.optimize import minimize
rng = np.random.default_rng(7); n = 4; D = 16; om = om_c1(n)
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
def rf(x):
    S, S2, Q = SSQ_fast(frame_from(x, D), n, 2, om); return -Q / torch.sqrt(S * S2 + 1e-300)
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = -rf(xt); g, = torch.autograd.grad(v, xt); return v.item(), g.numpy().copy()
def canon(x):
    z = frame_from(torch.tensor(x), D).T.detach().numpy(); return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
def cls(x):
    U = frame_from(torch.tensor(x), D).detach(); eps, _ = eps_plane(U, n, 2); sp = spectator_profile(U, n, 2)
    big = max([popc(B) for B, val in sp.items() if val < 1e-6], default=0)
    return f'eps={eps:.1e} spect={big} class={"P" if eps < 1e-7 else ("SPEC" if big else "OUT")}'
U = np.stack([dicke(n, 1), dicke(n, 2)]); x0 = np.concatenate([U.T.real.reshape(-1), U.T.imag.reshape(-1)])
H = torch.autograd.functional.hessian(rf, torch.tensor(x0)).numpy(); w, V = np.linalg.eigh((H + H.T) / 2)
for i in [len(w) - 1, [k for k in range(len(w)) if 0.06 < w[k] < 0.08][0]]:
    res = minimize(fg, x0 + 0.05 * V[:, i], jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'ftol': 1e-15, 'gtol': 1e-11})
    x = canon(res.x); v, g = fg(x)
    Hh = torch.autograd.functional.hessian(rf, torch.tensor(x)).numpy(); ww = np.linalg.eigvalsh((Hh + Hh.T) / 2)
    print(f'endpoint of ascent along eig {w[i]:+.4f}: r={-v:.10f} |grad|={np.linalg.norm(g):.1e} #ascent dirs={(ww > 1e-6).sum()} top={ww.max():+.3e} {cls(x)}', flush=True)
    for k in range(3):
        res2 = minimize(fg, x + 1e-2 * rng.standard_normal(x.size), jac=True, method='L-BFGS-B', options={'maxiter': 20000, 'ftol': 1e-16, 'gtol': 1e-12})
        print(f'    kick {k}: ascent ends at r={-res2.fun:.10f}  {cls(res2.x)}', flush=True)
