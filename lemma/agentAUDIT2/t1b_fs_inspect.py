import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math
from core import *
from adv import *
g = torch.Generator().manual_seed(11)
for dB, K, mode, cc in [(3, 2, 'free', None), (3, 2, 'ovl', (0.5, 0.5)), (3, 3, 'ovl', (0.3, 0.6))]:
    f = lambda p: fs_terms(*build(p, 2, dB, K, mode, c=cc))
    best = None
    for s in range(6):
        rat, gap, p = maximize(f, nparams(2, dB, K), gen=g, iters=400)
        if best is None or rat > best[0]: best = (rat, p)
    u0, us, v0, vs = build(best[1], 2, dB, K, mode, c=cc)
    ZA = tnorm(Zmat('A', u0, us, v0, vs)).item(); MM = 0.25 * tnorm(Mhat(u0, us, v0, vs)).item()
    DAU = math.sqrt(sum(DAsq(u0, u) for u in us).item()); DAV = math.sqrt(sum(DAsq(v0, v) for v in vs).item())
    e0 = E('A', u0, v0).item(); e1 = sum(E('A', a, b) for a in us for b in vs).item()
    nrm = math.sqrt((ip(u0,u0)*ip(v0,v0)).real.item())
    print(f'dB={dB} K={K} {mode} {cc}: ratio-1={best[0]-1:.2e} |ZA|1={ZA:.4f} Mhat/4={MM:.4f} DAU*DAV={DAU*DAV:.4f} sqrt(e0e1)={math.sqrt(e0*e1):.4f} e0={e0:.3e} e1={e1:.3e} |u0||v0|={nrm:.3f}')
    # replace 1/4 by 0.3 at this point
    print('    with 0.3 instead of 1/4 at this point: LHS-RHS =', ZA + 0.3 / 0.25 * MM - DAU * DAV - math.sqrt(e0 * e1))
