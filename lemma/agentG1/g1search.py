# maximise |gamma| (or other objective) over orthonormal frames x,y and ratio rho in [rlo,rhi], with slice penalty.
# usage: g1search.py n ns seed slice(0/1) rlo rhi [obj=absg|negg|posg]
import torch, sys, time, math
from g1lib import *
n = int(sys.argv[1]); ns = int(sys.argv[2]); seed = int(sys.argv[3]); onslice = int(sys.argv[4])
rlo = float(sys.argv[5]); rhi = float(sys.argv[6]); objn = sys.argv[7] if len(sys.argv) > 7 else 'absg'
torch.manual_seed(seed); D = 3 ** n
def rho_of(t): return rlo + (rhi - rlo) * torch.sigmoid(t)
best = None
for k in range(ns):
    P = torch.randn(4, D, 2).requires_grad_(True); t = torch.randn(1).requires_grad_(True)
    t0 = time.time()
    lams = [1., 10., 1e2, 1e3, 1e4, 1e5, 1e6, 1e7] if onslice else [0.]
    for lam in lams:
        opt = torch.optim.LBFGS([P, t], max_iter=800, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); x, y = frame(P, n); r = rho_of(t)[0]
            D1, D2 = dyads(x, y); g = Dform(D1, D2, n)
            o = {'absg': -g.abs(), 'negg': g.real, 'posg': -g.real}[objn]
            loss = o
            if onslice: loss = loss + lam * pair_pen(D1 + r * D2, n) / r ** 2
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x, y = frame(P, n); r = rho_of(t)[0].item(); rep = report(x, y, r, n)
    print(k, 'n', n, 'slice', onslice, 'rho %.4f |g| %.6f g %.5f%+.5fi b1 %.4f b2 %.4f slres %.1e (%.0fs)' % (
        r, rep['absg'], rep['gamma'].real, rep['gamma'].imag, rep['beta1'], rep['beta2'], rep['slice'], time.time() - t0), flush=True)
    if best is None or rep['absg'] > best[0]:
        best = (rep['absg'], x.clone(), y.clone(), r)
torch.save(dict(x=best[1], y=best[2], rho=best[3], absg=best[0]), 'pts/g1_n%d_sl%d_%g_%g_%s_%d.pt' % (n, onslice, rlo, rhi, objn, seed))
