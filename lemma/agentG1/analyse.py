# analyse saved extremal points: gamma, betas, implied rho, sector data, local ranks, product-vector distance of the planes.
# usage: analyse.py n file1.pt [file2.pt ...]
import torch, sys, itertools, numpy as np
from g1lib import *
n = int(sys.argv[1])
def red(v, i):
    T = v.reshape((3,) * n); T = torch.movedim(T, i, 0).reshape(3, -1); return T @ T.conj().T
def locranks(v): return [int((torch.linalg.eigvalsh(red(v, i)) > 1e-6).sum()) for i in range(n)]
def plane_rank(V, i):   # rank of the local support of a 2-plane span(V) at site i
    R = sum(red(V[:, k], i) for k in range(V.shape[1])); return int((torch.linalg.eigvalsh(R) > 1e-6).sum())
def prod_dist(V, tries=40):
    """min over unit c of 1 - max_i? use  sum_i (1 - lambda_max(rho_i)) as product defect of V c."""
    best = 9.
    for t in range(tries):
        p = torch.randn(4, requires_grad=True)
        opt = torch.optim.LBFGS([p], max_iter=300, line_search_fn='strong_wolfe')
        def cl():
            opt.zero_grad(); c = torch.complex(p[:2], p[2:]); c = c / c.norm(); v = V @ c
            L = sum(1 - torch.linalg.eigvalsh(red(v, i))[-1] for i in range(n)); L.backward(); return L
        opt.step(cl)
        with torch.no_grad():
            c = torch.complex(p[:2], p[2:]); c = c / c.norm(); v = V @ c
            best = min(best, sum(1 - torch.linalg.eigvalsh(red(v, i))[-1] for i in range(n)).item())
    return best
for f in sys.argv[2:]:
    d = torch.load(f); x, y = d['x'], d['y']; D1, D2 = dyads(x, y)
    g = Dform(D1, D2, n); b1 = Dform(D1, D1, n).real.item(); b2 = Dform(D2, D2, n).real.item()
    sd = sector_data(D1, D2, n)
    cross = [Dform(torch.outer(x[:, a], y[:, b].conj()), torch.outer(x[:, a], y[:, b].conj()), n).real.item() for a in range(2) for b in range(2)]
    print('==', f.split('/')[-1])
    print(' |g| %.6f g %s  beta1 %.4f beta2 %.4f  cross-dyad betas %s' % (g.abs(), complex(g), b1, b2, np.round(cross, 4)))
    print(' h', np.round(sd['h'], 4), ' g', np.round(sd['g'], 4), ' m1 %.4f%+.4fi' % (sd['m'][1].real, sd['m'][1].imag), ' H1 %.4f' % sd['H1'])
    print(' local ranks x1,x2,y1,y2:', [locranks(x[:, k]) for k in range(2)], [locranks(y[:, k]) for k in range(2)],
          ' plane ranks X,Y:', [plane_rank(x, i) for i in range(n)], [plane_rank(y, i) for i in range(n)])
    print(' product defect of span X %.2e, span Y %.2e' % (prod_dist(x), prod_dist(y)))
