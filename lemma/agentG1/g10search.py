# rho->0 problem G1_0: D1 = x1 y1^dag rank-one ON the slice, D2 = x2 y2^dag any orthonormal completion.
# maximise |D(D1,D2)| = |<x2, W(D1) y2>|, i.e. ||(1-x1x1^)W(D1)(1-y1y1^)||_op; also report ||W(D1)||_op.
# usage: g10search.py n ns seed
import torch, sys, time
from g1lib import *
n = int(sys.argv[1]); ns = int(sys.argv[2]); seed = int(sys.argv[3]); torch.manual_seed(seed); D = 3 ** n
for k in range(ns):
    P = torch.randn(4, D, 2).requires_grad_(True); t0 = time.time()
    for lam in [1., 10., 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]:
        opt = torch.optim.LBFGS([P], max_iter=800, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); x, y = frame(P, n); D1, D2 = dyads(x, y)
            loss = -Dform(D1, D2, n).abs() + lam * pair_pen(D1, n); loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x, y = frame(P, n); D1, D2 = dyads(x, y); g = Dform(D1, D2, n); W1 = Wop(D1, n)
        opn = torch.linalg.matrix_norm(W1, 2).item(); b1 = Dform(D1, D1, n).real.item(); b2 = Dform(D2, D2, n).real.item()
    print(k, 'n', n, '|g0| %.6f  ||W(D1)||op %.6f b1 %.4f b2 %.4f slres %.1e (%.0fs)' % (g.abs().item(), opn, b1, b2, pair_pen(D1, n).item(), time.time() - t0), flush=True)
    torch.save(dict(x=x, y=y), 'pts/g10_n%d_%d_%d.pt' % (n, seed, k))
