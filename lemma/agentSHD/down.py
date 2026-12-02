"""Test Down:  |T| p_T <= sum_{j in T} p_{T\\j}  for odd T, |T|>=3, rank-2 PSD C.  usage: down.py n d nst [agg]"""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
n, d, nst = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]); aggr = len(sys.argv) > 4
D = d ** n
Ts = [T for T in range(2 ** n) if popc(T) % 2 == 1 and popc(T) >= 3]
def val(x, T):
    V = torch.complex(x[:2 * D], x[2 * D:]).reshape(D, 2)
    p = pattern(V, n, d) / ((V.abs() ** 2).sum()) ** 2
    if aggr:
        k = popc(T); P = agg(p, n)
        return (n - k + 1) * P[k - 1] - k * P[k]
    return sum(p[T ^ (1 << j)] for j in range(n) if T >> j & 1) - popc(T) * p[T]
rng = np.random.default_rng(0)
seen = set()
for T in Ts:
    key = popc(T) if aggr else T
    if aggr and key in seen: continue
    seen.add(key)
    if not aggr and T != (1 << popc(T)) - 1: continue   # by symmetry test T = {0..k-1}
    def fg(x):
        xt = torch.tensor(x, requires_grad=True); v = val(xt, T); v.backward(); return v.item(), xt.grad.numpy().copy()
    best = min(minimize(fg, rng.standard_normal(4 * D), jac=True, method='L-BFGS-B', options={'maxiter': 3000}).fun for _ in range(nst))
    print(f'Down n={n} d={d} |T|={popc(T)} {"aggregated" if aggr else "per-T"}: min slack = {best:+.3e}', flush=True)
