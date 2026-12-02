import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tfos import *
import time
name = sys.argv[1]; nst = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 0
fun = {'exact': exc_exact, 'lb2': exc_lb2, 'uv': exc_uv, 'split': split_obj}[name]
rng = np.random.default_rng(seed); best = 9; t0 = time.time()
for st in range(nst):
    p = torch.tensor(rng.standard_normal(64), requires_grad=True)
    opt = torch.optim.LBFGS([p], max_iter=400, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-14)
    def closure():
        opt.zero_grad(); v = fun(p); v.backward(); return v
    try:
        opt.step(closure); v = fun(p).item()
    except Exception as e:
        print('err', e); continue
    print(f'start {st}: {v:+.3e}', flush=True)
    if v < best: best = v; np.save(f'adv_{name}.npy', p.detach().numpy())
print(name, 'best', best, 'time', time.time() - t0)
