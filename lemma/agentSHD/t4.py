import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentSHD')
from shd import *
from scipy.optimize import minimize
# Lambda(E) = sum_{K subset E} (-1)^{|E\K|} ||Tr_K C||^2 ; h(K) = f[[n]\K]
def Lam(V, n, d):
    f = purity_profile(V, n, d); full = 2**n - 1
    out = {}
    for E in range(2**n):
        acc = 0
        K = E
        while True:
            acc = acc + (-1) ** popc(E ^ K) * f[full ^ K]
            if K == 0: break
            K = (K - 1) & E
        out[E] = acc
    return out
n, d = int(sys.argv[1]), int(sys.argv[2])
rng = np.random.default_rng(0)
for E in [3, 7, 15][: n - 1]:
    if E >= 2**n: continue
    def val(x):
        V = torch.complex(x[:d**n*2], x[d**n*2:]).reshape(d**n, 2)
        return Lam(V, n, d)[E] / ((V.abs()**2).sum())**2
    def fg(x):
        xt = torch.tensor(x, requires_grad=True); v = val(xt); v.backward(); return v.item(), xt.grad.numpy().copy()
    best = min(minimize(fg, rng.standard_normal(4*d**n), jac=True, method='L-BFGS-B').fun for _ in range(6))
    print(f'n={n} d={d} |E|={popc(E)}: min Lambda(E)/(TrC)^2 = {best:+.4f}')
