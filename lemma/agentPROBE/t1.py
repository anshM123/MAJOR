import sys, itertools, math, torch, time
sys.path.insert(0, '.'); from plib import *
torch.set_num_threads(2)
n = int(sys.argv[1]); s = float(sys.argv[2]); nst = int(sys.argv[3])
N = 3 ** n; pairs = list(itertools.combinations(range(n), 2))

def nrm(C): return torch.sum(torch.abs(C) ** 2)
def obj_q(C): return q(C, n, s) / nrm(C)
def obj_a(C):
    Y, X = PI_terms(C, n, s, 0, 1); return (Y - X) / nrm(C)
def vals_pairs(C):
    return torch.stack([(lambda t: t[0] - t[1])(PI_terms(C, n, s, i, j)) for i, j in pairs]) / nrm(C)
def obj_b(C, beta=400.0):  # smooth max over pairs
    v = vals_pairs(C); return torch.logsumexp(beta * v, 0) / beta

def opt(f, seed, iters=300):
    g = torch.Generator().manual_seed(seed)
    p = torch.randn(4, N, 2, generator=g).requires_grad_()
    o = torch.optim.LBFGS([p], lr=1, max_iter=iters, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
    def cl():
        o.zero_grad(); v = f(lowrank(p, N)); v.backward(); return v
    o.step(cl)
    return lowrank(p.detach(), N)

t0 = time.time(); res = {}
for name, f in [('q', obj_q), ('a', obj_a), ('b', obj_b)]:
    best = None
    for sd in range(nst):
        C = opt(f, 1000 * hash(name) % 997 + sd)
        v = vals_pairs(C); val = {'q': obj_q(C).item(), 'a': v[0].item(), 'b': v.max().item()}[name]
        if best is None or val < best[0]: best = (val, C, v, obj_q(C).item())
    res[name] = best
    print(f"n={n} s={s} [{name}] min={best[0]:.6e}  pair-values=[{best[2].min().item():.4e},{best[2].max().item():.4e}]  q/|C|^2={best[3]:.6e}", flush=True)
torch.save({k: v[1] for k, v in res.items()}, f't1_n{n}_s{s}.pt')
print('formula 0.2*0.6^(n-1)=', 0.2 * 0.6 ** (n - 1) if s == 0.4 else 0, ' time', round(time.time() - t0, 1))
