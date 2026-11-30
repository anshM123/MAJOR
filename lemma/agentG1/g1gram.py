# G1 search without a ratio parameter: the slice for C = s1 D1 + s2 e^{i th} D2 is equivalent to linear dependence of
# u_k = (Tr_ij D_k)_{i<j}; penalty = Gram determinant ||u1||^2||u2||^2 - |<u1,u2>|^2 (closure includes the rho->0 problem).
# usage: g1gram.py n ns seed [obj=absg] [init=rand|file.pt] [noise]
import torch, sys, time, itertools
from g1lib import *
n = int(sys.argv[1]); ns = int(sys.argv[2]); seed = int(sys.argv[3]); objn = sys.argv[4] if len(sys.argv) > 4 else 'absg'
init = sys.argv[5] if len(sys.argv) > 5 else 'rand'; noise = float(sys.argv[6]) if len(sys.argv) > 6 else 0.3
torch.manual_seed(seed); D = 3 ** n
pairs = list(itertools.combinations(range(n), 2))
def uvec(Dk): return torch.cat([ptr(Dk, J, n).reshape(-1) for J in pairs])
def gram_pen(D1, D2):
    u1 = uvec(D1); u2 = uvec(D2)
    return (u1.norm() ** 2) * (u2.norm() ** 2) - torch.vdot(u1, u2).abs() ** 2, u1, u2
def implied(x, y):
    D1, D2 = dyads(x, y); _, u1, u2 = gram_pen(D1, D2)
    # best c with u1 + c u2 ~ 0 (or reversed if u2 bigger)
    if u2.norm() >= u1.norm():
        c = -torch.vdot(u2, u1) / torch.vdot(u2, u2); res = (u1 + c * u2).norm() / max(u1.norm().item(), 1e-300); rho = abs(c.item())
    else:
        c = -torch.vdot(u1, u2) / torch.vdot(u1, u1); res = (u2 + c * u1).norm() / max(u2.norm().item(), 1e-300); rho = 1 / max(abs(c.item()), 1e-300)
    return rho, res.item(), u1.norm().item(), u2.norm().item()
def start():
    if init == 'rand': return torch.randn(4, D, 2)
    d = torch.load(init); x, y = d['x'], d['y']
    return torch.stack([x.real, x.imag, y.real, y.imag]) + noise * torch.randn(4, D, 2) / D ** .5
for k in range(ns):
    P = start().requires_grad_(True); t0 = time.time()
    for lam in [1., 10., 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8]:
        opt = torch.optim.LBFGS([P], max_iter=600, line_search_fn='strong_wolfe', tolerance_grad=1e-13, tolerance_change=1e-16)
        def closure():
            opt.zero_grad(); x, y = frame(P, n); D1, D2 = dyads(x, y); g = Dform(D1, D2, n)
            o = {'absg': -g.abs(), 'negg': g.real}[objn]
            gp, _, _ = gram_pen(D1, D2); loss = o + lam * gp; loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        x, y = frame(P, n); D1, D2 = dyads(x, y); g = Dform(D1, D2, n); gp, _, _ = gram_pen(D1, D2)
        rho, res, n1, n2 = implied(x, y)
        b1 = Dform(D1, D1, n).real.item(); b2 = Dform(D2, D2, n).real.item()
    print(k, 'n', n, init.split('/')[-1], '|g| %.7f g %+.5f%+.5fi b1 %.4f b2 %.4f rho %.4f relres %.1e |u1| %.2e |u2| %.2e gram %.1e (%.0fs)' % (
        g.abs().item(), g.real.item(), g.imag.item(), b1, b2, rho, res, n1, n2, gp.item(), time.time() - t0), flush=True)
    torch.save(dict(x=x, y=y), 'pts/gg_n%d_%s_%d_%d.pt' % (n, init.split('/')[-1].replace('.pt', ''), seed, k))
