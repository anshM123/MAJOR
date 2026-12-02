"""Adversarial minimisation of a pattern functional F(C)/(Tr C)^2 over rank-2 PSD C on (C^d)^n.
usage: advmon.py n d which nst seed     which in {T1, MON, BEST} ;  BEST = max_j [Phi1 - avg-Haar branch Phi1 at site j]
starts: random, GHZ+noise, W-core+noise, Dicke+noise (cycled)."""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from mlib import *
from scipy.optimize import minimize
n, d, which, nst, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
D = d**n; rng = np.random.default_rng(seed)
sz = torch.tensor(sizes(n)); cv = torch.tensor([c1(k) for k in range(n+1)])
def Tvec(p):  # per-T coefficient tensor
    return cv[sz]
cT = cv[sz]
inT = torch.tensor([[1.0 if T >> j & 1 else 0. for j in range(n)] for T in range(2**n)])   # (2^n, n)
def val(x):
    V = torch.complex(x[:2*D], x[2*D:]).reshape(D, 2)
    p = pat(V, n, d); tr = (V.abs()**2).sum()
    if which == 'T1': v = (cT*p).sum()
    elif which == 'MON': v = (cT*((d-1)*n + 2*sz)*p).sum()
    elif which == 'BEST':   # max over sites j of sum_T c(|T|)[1 - 2/(d+1) 1_{j not in T}] p_T ; use smooth max (logsumexp) with sharpness
        per = ((cT*p)[:, None]*(1 - 2/(d+1)*(1-inT))).sum(0)
        v = 0.02*torch.logsumexp(per/0.02, 0)
    return v/tr**2
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
def start(k):
    z = rng.standard_normal((D, 2)) + 1j*rng.standard_normal((D, 2))
    base = [None, ghz(n, d), np.stack([ket([0]*n, d), sum(ket([1 if i == j else 0 for i in range(n)], d) for j in range(n))/n**.5], 1)][k % 3]
    if base is not None: z = base + 0.15*z/np.sqrt(D)
    return np.concatenate([z.real.ravel(), z.imag.ravel()])
best = (1e9, None); t0 = time.time()
for k in range(nst):
    r = minimize(fg, start(k), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    if r.fun < best[0]: best = (r.fun, r.x)
    print(f'  start {k}: {r.fun:+.3e}  ({time.time()-t0:.0f}s)', flush=True)
print(f'{which} n={n} d={d} rank2 adversarial min = {best[0]:+.3e}', flush=True)
np.save(f'adv_{which}_n{n}_d{d}_s{seed}.npy', best[1])
