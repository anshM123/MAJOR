# adversarial RS search; save all starts that are tight with nonzero correction
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
n = int(sys.argv[1]); seed=int(sys.argv[2]); w=float(sys.argv[3]) if len(sys.argv)>3 else 1.0
rng=np.random.default_rng(seed); keep=[]; best=-9
for st in range(n):
    p = torch.tensor(rng.standard_normal(41), requires_grad=True)
    opt = torch.optim.LBFGS([p], max_iter=800, line_search_fn='strong_wolfe', tolerance_grad=1e-13, tolerance_change=1e-16)
    def cl():
        opt.zero_grad(); v=-t_rs(p,w)[0]; v.backward(); return v
    for _ in range(3): opt.step(cl)
    v, parts = t_rs(p,w); v=v.item(); best=max(best,v)
    k=sum(b for a,b in parts)
    print(st, round(v,10), 'sumcorr',round(k,5), [(round(a,4),round(b,4)) for a,b in parts], flush=True)
    if k>1e-4: keep.append(p.detach().numpy().copy())
print('w',w,'max',best)
if keep: np.save('tight_%d_w%g.npy'%(seed,w), np.array(keep))
