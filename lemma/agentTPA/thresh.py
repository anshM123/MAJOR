"""agentTPA: threshold scan for (P1) on the TPA class (phi0, chi0 products) -- continuation in t from a seed.
usage: python3 -I thresh.py m d seedfile t1 t2 ... ; prints max gap at each t (warm start + random restarts)."""
import sys, os
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np, torch
from scipy.optimize import minimize
import tpalib as T
sys.path.insert(0, HERE)
from adv import Layout
torch.set_default_dtype(torch.float64)
m, d = int(sys.argv[1]), int(sys.argv[2]); seedf = sys.argv[3]; STMT = os.environ.get('STMT', 'P1'); ts = [float(eval(a)) for a in sys.argv[4:]]
lay = Layout(m, d, 'tpa')
rng = np.random.default_rng(0)
X = np.load(seedf) if seedf != 'none' else None
def pack_from(X):
    # products: take leading singular vectors of phi0, chi0 reshaped per site (works for exact products)
    out = []
    for k, v in enumerate(X):
        if k in (0, 2):
            w = v.reshape((d,) * m); fac = []
            for j in range(m):
                M = np.moveaxis(w, j, 0).reshape(d, -1); u, s, vh = np.linalg.svd(M); fac.append(u[:, 0] * np.sqrt(s[0]))
            z = np.array(fac); out.append(np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
        else:
            out.append(np.concatenate([v.real, v.imag]))
    return np.concatenate(out)
x = pack_from(X) if X is not None else rng.standard_normal(lay.n)
for t in ts:
    def fg(z):
        p = torch.tensor(z, requires_grad=True); q = T.q_all(*lay.unpack(p), m, d, t); v = q[STMT]; (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = (-1e9, None)
    for k in range(6):
        x0 = x if k == 0 else x + 0.05 * k * rng.standard_normal(lay.n)
        r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        if -r.fun > best[0]: best = (-r.fun, r.x)
    x = best[1]
    print(f'THR m={m} d={d} t={t:.4f} max {STMT} gap {best[0]:+.4e}', flush=True)
    if best[0] > 1e-7:
        np.save(os.path.join(HERE, f'thr_{STMT}_m{m}_d{d}_t{t:.4f}.npy'), np.stack([v.detach().numpy().reshape(-1) for v in lay.unpack(torch.tensor(x))]))
