import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
t = 2/3; n, d, r = 3, 3, 3
cvec = torch.tensor([c_T2(k, t) for k in range(n + 1)])
def val(x):
    V = torch.complex(x[:d**n*r], x[d**n*r:]).reshape(d**n, r)
    return (cvec * agg(pattern(V, n, d), n)).sum() / ((V.abs()**2).sum()) ** 2
def fg(x):
    xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
rng = np.random.default_rng(3); best = (9, None)
for s in range(8):
    res = minimize(fg, rng.standard_normal(2 * d**n * r), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
    if res.fun < best[0]: best = (res.fun, res.x)
x = best[1]; V = torch.complex(torch.tensor(x[:d**n*r]), torch.tensor(x[d**n*r:])).reshape(d**n, r)
V = V / (V.abs()**2).sum().sqrt()
P = agg(pattern(V, n, d), n); print('val', best[0], 'P_k', P.numpy())
f = purity_profile(V, n, d); print('purities', f.numpy().round(5))
C = V @ V.conj().T; print('eig', torch.linalg.eigvalsh(C).numpy().round(4)[-4:])
# compare totally antisymmetric state on 3 qutrits, and the rank-3 projector onto Sym? try candidates
import itertools
def perm_sign(p):
    s = 1; p = list(p)
    for i in range(len(p)):
        for j in range(i + 1, len(p)):
            if p[i] > p[j]: s = -s
    return s
a = torch.zeros(27, dtype=CT)
for p in itertools.permutations(range(3)): a[p[0]*9+p[1]*3+p[2]] = perm_sign(p)
a = a / a.norm()
for nm, W in [('antisym rank1', a[:, None])]:
    print(nm, agg(pattern(W, n, d), n).numpy(), (cvec * agg(pattern(W, n, d), n)).sum().item())
