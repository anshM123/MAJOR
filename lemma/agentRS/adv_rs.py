import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
n = int(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
rng=np.random.default_rng(seed); best=(-9,None)
for st in range(n):
    p = torch.tensor(rng.standard_normal(41), requires_grad=True)
    opt = torch.optim.LBFGS([p], max_iter=800, line_search_fn='strong_wolfe', tolerance_grad=1e-13, tolerance_change=1e-16)
    def cl():
        opt.zero_grad(); v=-t_rs(p)[0]; v.backward(); return v
    for _ in range(3): opt.step(cl)
    v, parts = t_rs(p); v=v.item()
    print(st, round(v,10), [(round(a,4),round(b,4)) for a,b in parts], flush=True)
    if v>best[0]: best=(v,p.detach().numpy().copy())
print('max',best[0]); np.save('adv_rs_%d.npy'%seed, best[1])
