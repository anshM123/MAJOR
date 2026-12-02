"""adversarial bug-check of Theorem M class: phi_k = z_k (x) phi'_k, z0,z1 products orthogonal at every K-site.
usage: advM.py k mR d t stmt base nrand    base in eq|one|none ; stmt in Pk|P1|O1"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, time
from scipy.optimize import minimize
import o1lib as L, blib as B
torch.set_default_dtype(torch.float64)
k, mR, d = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); t = eval(sys.argv[4]); st = sys.argv[5]; base = sys.argv[6]; nr = int(sys.argv[7])
m = k + mR; D = d ** m; DR = d ** mR
def cvec(x): n = x.numel() // 2; return torch.complex(x[:n], x[n:])
def unpack(x):
    i = 0; a = []; b = []
    for j in range(k):
        p = cvec(x[i:i+2*d]); q = cvec(x[i+2*d:i+4*d]); i += 4*d
        p = p / torch.linalg.norm(p); q = q - torch.vdot(p, q) * p; q = q / torch.linalg.norm(q)
        a.append(p); b.append(q)
    if base == 'eq':
        q0 = cvec(x[i:i+2*DR]); i += 2*DR; q0 = q0/torch.linalg.norm(q0); q1 = q0
    elif base == 'one':
        q0 = cvec(x[i:i+2*d]); q1 = cvec(x[i+2*d:i+4*d]); i += 4*d; q0 = q0/torch.linalg.norm(q0); q1 = q1/torch.linalg.norm(q1)
    else:
        q0 = q1 = torch.ones(1, dtype=torch.complex128)
    c0 = cvec(x[i:i+2*D]); c1 = cvec(x[i+2*D:i+4*D]); c0 = c0/torch.linalg.norm(c0); c1 = c1/torch.linalg.norm(c1)
    za = a[0]; zb = b[0]
    for j in range(1, k): za = torch.kron(za, a[j]); zb = torch.kron(zb, b[j])
    p0 = torch.kron(za, q0); p1 = torch.kron(zb, q1)
    return [v.reshape((d,)*m) for v in (p0, p1, c0, c1)]
npar = 4*d*k + (2*DR if base=='eq' else (4*d if base=='one' else 0)) + 4*D
f = getattr(B, st)
def fg(x):
    p = torch.tensor(x, requires_grad=True); v = f(unpack(p), m, d, t); (-v).backward()
    return -v.item(), np.nan_to_num(p.grad.numpy().copy())
rng = np.random.default_rng(7); best = -1e9; t0 = time.time()
for i in range(nr):
    x0 = rng.standard_normal(npar)
    if i % 3 == 1:   # chi near phi
        pass
    r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 400})
    best = max(best, -r.fun)
print(f'advM k={k} mR={mR} d={d} base={base} t={t:.4f} {st}: max gap {best:+.3e} ({nr} starts, {time.time()-t0:.0f}s)', flush=True)
