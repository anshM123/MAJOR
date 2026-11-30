# "genuinely qutrit" G1 search: maximise |gamma| on the slice (Gram penalty) subject to
#   lambda_min(rho_i^{x1}+rho_i^{y2}) >= delta and lambda_min(rho_i^{x2}+rho_i^{y1}) >= delta at EVERY site i
#   (so neither B(x1,y2) nor B(x2,y1) can be a local-qubit (product-output) vector), and
#   1 - lambda_max(rho_i^{v}) >= delta at every site for each of the four vectors (no product vector among them).
# usage: qsearch.py n ns seed delta
import torch, sys, time, itertools
from g1lib import *
n = int(sys.argv[1]); ns = int(sys.argv[2]); seed = int(sys.argv[3]); delta = float(sys.argv[4])
torch.manual_seed(seed); D = 3 ** n; pairs = list(itertools.combinations(range(n), 2))
def red(v, i):
    T = torch.movedim(v.reshape((3,) * n), i, 0).reshape(3, -1); return T @ T.conj().T
def uvec(Dk): return torch.cat([ptr(Dk, J, n).reshape(-1) for J in pairs])
def cons(x, y):
    v = 0.
    for i in range(n):
        for (p, q) in [(x[:, 0], y[:, 1]), (x[:, 1], y[:, 0])]:
            v = v + torch.relu(delta - torch.linalg.eigvalsh(red(p, i) + red(q, i))[0]) ** 2
        for w in [x[:, 0], x[:, 1], y[:, 0], y[:, 1]]:
            v = v + torch.relu(delta - (1 - torch.linalg.eigvalsh(red(w, i))[-1])) ** 2
    return v
for k in range(ns):
    P = torch.randn(4, D, 2).requires_grad_(True); t0 = time.time()
    for lam in [1., 10., 1e2, 1e3, 1e4, 1e5, 1e6, 1e7]:
        opt = torch.optim.LBFGS([P], max_iter=500, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
        def closure():
            opt.zero_grad(); x, y = frame(P, n); D1, D2 = dyads(x, y); g = Dform(D1, D2, n)
            u1 = uvec(D1); u2 = uvec(D2); gp = u1.norm() ** 2 * u2.norm() ** 2 - torch.vdot(u1, u2).abs() ** 2
            loss = -g.abs() + lam * (gp + cons(x, y)); loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x, y = frame(P, n); D1, D2 = dyads(x, y); g = Dform(D1, D2, n); u1 = uvec(D1); u2 = uvec(D2)
        gp = (u1.norm() ** 2 * u2.norm() ** 2 - torch.vdot(u1, u2).abs() ** 2).item(); cv = cons(x, y).item()
        rho = (u1.norm() / u2.norm()).item()
    print(k, 'n', n, 'delta', delta, '|g| %.6f b1 %.4f b2 %.4f rho~%.3f gram %.1e cons %.1e |u| %.2e %.2e (%.0fs)' % (
        g.abs(), Dform(D1, D1, n).real, Dform(D2, D2, n).real, rho, gp, cv, u1.norm(), u2.norm(), time.time() - t0), flush=True)
    torch.save(dict(x=x, y=y), 'pts/q_n%d_%g_%d_%d.pt' % (n, delta, seed, k))
