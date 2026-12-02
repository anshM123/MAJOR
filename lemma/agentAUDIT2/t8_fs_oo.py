# FS adversarial with family rank forced (fixed overlaps + orthonormal perpendicular parts), and near-u0 seeds.
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math
torch.set_num_threads(1)
from core import *
from adv import unit, perp, maximize
g = torch.Generator().manual_seed(21)
def mk(dB, K, cc, near=False):
    n = 2 * dB
    def cm(p, i): return torch.complex(p[2 * n * i: 2 * n * i + n], p[2 * n * i + n: 2 * n * (i + 1)]).reshape(2, dB)
    def fun(p):
        u0, v0 = cm(p, 0), cm(p, 1); us = [cm(p, 2 + k) for k in range(K)]; vs = [cm(p, 2 + K + k) for k in range(K)]
        if cc is not None:
            u0n, v0n = unit(u0), unit(v0)
            Wu = torch.linalg.qr(torch.stack([perp(u, u0n).flatten() for u in us], 1))[0]
            Wu = torch.linalg.qr(Wu - u0n.flatten()[:, None] * (u0n.flatten().conj() @ Wu)[None, :])[0]
            Wv = torch.linalg.qr(torch.stack([perp(v, v0n).flatten() for v in vs], 1))[0]
            Wv = torch.linalg.qr(Wv - v0n.flatten()[:, None] * (v0n.flatten().conj() @ Wv)[None, :])[0]
            us = [cc[0] * u0n + math.sqrt(1 - cc[0] ** 2) * Wu[:, k].reshape(2, dB) for k in range(K)]
            vs = [cc[1] * v0n + math.sqrt(1 - cc[1] ** 2) * Wv[:, k].reshape(2, dB) for k in range(K)]
        return fs_terms(u0, us, v0, vs)
    return fun, 2 * n * (2 + 2 * K)
for dB, K in [(3, 2), (3, 3), (4, 2), (5, 2)]:
    for cc in [(0.3, 0.6), (0.0, 0.0), (0.8, 0.5), (0.95, 0.95)]:
        fun, npar = mk(dB, K, cc)
        best = max(maximize(fun, npar, gen=g, iters=300)[0] for _ in range(3))
        print(f'FS oo dB={dB} K={K} ovl={cc}: max ratio - 1 = {best - 1:+.3e}', flush=True)
    fun, npar = mk(dB, K, None); n = 2 * dB; bests = []
    for s in range(3):
        x0 = torch.randn(npar, generator=g)
        for k in range(K):
            x0[2 * n * (2 + k): 2 * n * (3 + k)] = x0[:2 * n] * (1 + 0.5 * k) + 1e-3 * torch.randn(2 * n, generator=g)
            x0[2 * n * (2 + K + k): 2 * n * (3 + K + k)] = x0[2 * n:4 * n] * (1 - 0.3 * k) + 1e-3 * torch.randn(2 * n, generator=g)
        bests.append(maximize(fun, npar, x0=x0, iters=300)[0])
    print(f'FS near-u0 seeds dB={dB} K={K}: max ratio - 1 = {max(bests) - 1:+.3e}', flush=True)
