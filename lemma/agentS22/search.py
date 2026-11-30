# penalty search: maximise (S1 - lam S2)/||C||^2 over rank-2 C = X Y^dag
import sys, torch, numpy as np, itertools, time
from s22lib import *
n = int(sys.argv[1]); d = int(sys.argv[2]); nstart = int(sys.argv[3]); seed = int(sys.argv[4])
r = int(sys.argv[5]) if len(sys.argv) > 5 else 2
torch.manual_seed(seed); np.random.seed(seed)
D = d**n
best = (-1, None)
for s in range(nstart):
    p = torch.randn(4, D, r)
    p.requires_grad_(True)
    for lam in [3., 30., 300., 3000., 3e4, 3e5]:
        opt = torch.optim.LBFGS([p], max_iter=400, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
        def closure():
            opt.zero_grad()
            X = torch.complex(p[0], p[1]); Y = torch.complex(p[2], p[3])
            f0, s1, s2, _ = stats(X, Y, n, d)
            loss = -(s1 - lam * s2) / f0
            loss.backward(); return loss
        opt.step(closure)
    with torch.no_grad():
        X = torch.complex(p[0], p[1]); Y = torch.complex(p[2], p[3])
        f0, s1, s2, f1 = stats(X, Y, n, d)
        C = build_C(X, Y); sv = torch.linalg.svdvals(C)[:3]
        val = (s1/f0).item()
        print(f"start {s}: S1/|C|^2 = {val:.8f}  S2/|C|^2 = {(s2/f0).item():.2e}  f1={[round((x/f0).item(),4) for x in f1]} sv={[round(v.item(),4) for v in sv/sv[0]]}", flush=True)
        if val > best[0] and (s2/f0).item() < 1e-6:
            best = (val, p.detach().clone())
print("BEST", best[0])
torch.save(best[1], f"best_{n}_{d}_{r}_{seed}.pt")
