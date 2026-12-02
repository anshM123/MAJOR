import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tfos import *
lam = float(sys.argv[1]); nst = int(sys.argv[2]); fun = make_pen(lam)
rng = np.random.default_rng(7); best = 9
for st in range(nst):
    p = torch.tensor(rng.standard_normal(64), requires_grad=True)
    opt = torch.optim.LBFGS([p], max_iter=400, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-14)
    def cl():
        opt.zero_grad(); v = fun(p); v.backward(); return v
    opt.step(cl); v = fun(p).item()
    if v < best: best = v; np.save(f'advpen_{lam}.npy', p.detach().numpy())
    print(st, f'{v:+.3e}', 'asum', round(asum(p).item(), 4), flush=True)
print('lam', lam, 'best', best)
