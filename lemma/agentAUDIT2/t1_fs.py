import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math, time
from core import *
from adv import *
g = torch.Generator().manual_seed(7)
# 1) random check + basis invariance of ||Mhat||_1 (Remark 1)
worst = -1; binv = 0
for dB in [2, 3, 4]:
    for K in [1, 2, 3]:
        for _ in range(30):
            p = torch.randn(nparams(2, dB, K), generator=g) * torch.exp(torch.randn(1, generator=g))
            u0, us, v0, vs = build(p, 2, dB, K, 'free')
            l, r = fs_terms(u0, us, v0, vs)
            worst = max(worst, (l / r).item())
            O = torch.linalg.qr(crandn(dB, dB, gen=g))[0]; Op = torch.linalg.qr(crandn(dB, dB, gen=g))[0]
            M = crandn(2, 2, gen=g)
            m1 = tnorm(Mhat(u0, us, v0, vs))
            m2 = tnorm(Mhat(M @ u0 @ O, [M @ u @ O for u in us], M @ v0 @ Op, [M @ v @ Op for v in vs]))
            binv = max(binv, abs(m2 / (abs(torch.linalg.det(M)) ** 2) - m1).item() / m1.item())
print('FS random: max LHS/RHS', worst, '; covariance/basis-invariance rel err of ||Mhat||_1', binv)
# 2) adversarial
mode = sys.argv[1] if len(sys.argv) > 1 else 'free'
for dB, K in [(3, 1), (3, 2), (3, 3), (4, 2)]:
    best = (-1, None)
    for s in range(int(os.environ.get("NS","6"))):
        if mode == 'free':
            f = lambda p: fs_terms(*build(p, 2, dB, K, 'free'))
        else:
            cc = [(0.3, 0.6), (0.7, 0.2), (0.9, 0.9), (0.5, 0.5), (0.1, 0.95), (0.6, 0.6)][s % 6]
            f = lambda p, cc=cc: fs_terms(*build(p, 2, dB, K, 'ovl', c=cc))
        rat, gap, p = maximize(f, nparams(2, dB, K), gen=g, iters=400)
        best = max(best, (rat, s), key=lambda z: z[0])
    print(f'FS adversarial mode={mode} dB={dB} K={K}: max LHS/RHS - 1 = {best[0]-1:.3e} (seed {best[1]})', flush=True)
