import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math
torch.set_num_threads(1)
from core import *
from adv import unit, perp, maximize
from t5_adv import make_fun
g = torch.Generator().manual_seed(99)
d = 3
for obj, K, cc in [('split', 3, (0.3, 0.6)), ('split', 2, (0.9, 0.9)), ('T0.6666666666666666', 3, (0.9, 0.9)), ('T1.0', 2, (0.5, 0.5)), ('fp1', 2, (0.9, 0.9))]:
    fun, npar = make_fun(obj, d, K, None, 'ovl', cc, 0)
    best = None
    for s in range(4):
        rat, gap, p = maximize(fun, npar, gen=g, iters=300)
        if best is None or rat > best[0]: best = (rat, p)
    p = best[1]; n = d * d
    cm = lambda i: torch.complex(p[2 * n * i: 2 * n * i + n], p[2 * n * i + n: 2 * n * (i + 1)]).reshape(d, d)
    u0, v0 = unit(cm(0)), unit(cm(1))
    us = [cc[0] * u0 + math.sqrt(1 - cc[0] ** 2) * unit(perp(cm(2 + k), u0)) for k in range(K)]
    vs = [cc[1] * v0 + math.sqrt(1 - cc[1] ** 2) * unit(perp(cm(2 + K + k), v0)) for k in range(K)]
    with torch.no_grad():
        Zn = {S: tnorm(Zmat(S, u0, us, v0, vs)).item() for S in SETS}
        E0 = {S: E(S, u0, v0).item() for S in SETS}; E1 = {S: sum(E(S, a, b) for a in us for b in vs).item() for S in SETS}
        DU = math.sqrt(sum(Dsq(u0, u) for u in us).item()); DV = math.sqrt(sum(Dsq(v0, v) for v in vs).item())
        sv_u0 = torch.linalg.svdvals(u0).numpy().round(4); sv_v0 = torch.linalg.svdvals(v0).numpy().round(4)
        rk_u = torch.linalg.matrix_rank(torch.stack([u.flatten() for u in us]), tol=1e-6).item()
    print(f'{obj} K={K} ovl={cc}: ratio-1={best[0]-1:+.2e}  |Z|1={ {k: round(v,4) for k,v in Zn.items()} } E0={ {k: round(v,4) for k,v in E0.items()} } E1={ {k: round(v,4) for k,v in E1.items()} } DU*DV={DU*DV:.4f} schmidt(u0)={sv_u0} schmidt(v0)={sv_v0} famrank={rk_u}')
