"""Adversarial search for T1/T2 in the reduced form  r = -Q/sqrt(S S') <= 1  (Q >= -sqrt(SS')).
usage: adv.py n d which nst seed [start]   start in {rand, ghzpm, wcore, dicke}"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
n, d, which, nst, seed = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
start = sys.argv[6] if len(sys.argv) > 6 else 'rand'
t = 2 / 3
cf = {'T1': c_T1, 'T2': (lambda k: c_T2(k, t)), 'T3': (lambda k: (-1) ** k * ((1 + 2 * t) ** k - 1) - (2 * t if k % 2 else 0))}[which]
sgn = -1 if which == 'T3' else 1   # T3 (Hermitian, C = a P0 - b P1): need Q <= sqrt(SS'), i.e. -Q/sqrt >= -1
cvec = torch.tensor([cf(k) for k in range(n + 1)])
D = d ** n
def unpack(x):
    z = torch.complex(x[:2 * D], x[2 * D:]).reshape(D, 2)
    Q_, _ = torch.linalg.qr(z); return Q_
def parts(U):
    u0, u1 = U[:, 0], U[:, 1]
    s = agg(walsh(cross_profile(u0, u0, n, d), n), n); s2 = agg(walsh(cross_profile(u1, u1, n, d), n), n)
    q = agg(walsh(cross_profile(u0, u1, n, d), n), n)
    return (cvec * s).sum(), (cvec * s2).sum(), (cvec * q).sum()
def obj(x):
    S, S2, Q = parts(unpack(x))
    return sgn * Q / (S * S2 + 1e-12).sqrt()    # minimise sgn*Q/sqrt(SS'):  >= -1 required
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = obj(xt); v.backward(); return v.item(), np.nan_to_num(xt.grad.numpy().copy())
rng = np.random.default_rng(seed)
def x0():
    if start == 'rand': return rng.standard_normal(4 * D)
    if start == 'ghzpm': U = ghzpm(n, d)
    elif start == 'wcore': U = wcore(n, d)
    else: U = torch.stack([dicke(n, 1), dicke(n, 2)], 1) if d == 2 else ghzpm(n, d)
    z = U.numpy() + 0.15 * (rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2)))
    return np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])
best = (9, None)
for s in range(nst):
    res = minimize(fg, x0(), jac=True, method='L-BFGS-B', options={'maxiter': 4000})
    if res.fun < best[0]: best = (res.fun, res.x)
U = unpack(torch.tensor(best[1])); S, S2, Q = parts(U)
np.save(f'/tmp/claude-0/-home-user-MAJOR/60eea3a7-07d6-5453-af55-c4346d86f9b5/scratchpad/adv_{which}_n{n}_d{d}_{start}_{seed}.npy', U.numpy())
print(f'{which} n={n} d={d} start={start} seed={seed}: min sgn*Q/sqrt(SS\') = {best[0]:+.6f}  (S={S:.4f}, S\'={S2:.4f}, Q={Q:+.4f})', flush=True)
