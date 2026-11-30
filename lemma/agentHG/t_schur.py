"""check [proved] Khatri-Rao bound: product plane span{x,y}, k sites with x_i, y_i independent:
lambda_min(G) >= (1-2s)^k (1-s)^(n-k); and pure-ray upper bound lambda_min <= (1-s)^n."""
import sys, torch; sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *
torch.set_num_threads(1); s = 0.4; worst = {}
for n in (2, 3, 4):
    g = torch.Generator().manual_seed(n)
    for trial in range(60):
        k = 1 + trial % n
        xs = [rnd((3,), g) for _ in range(n)]
        ys = [rnd((3,), g) if i < k else xs[i] * (0.3 + 0.7j) for i in range(n)]
        B = lowdin(torch.stack([kron_list(xs), kron_list(ys)], 1))
        lm = lmin(Gmat(B, n, s)).item(); lb = (1 - 2 * s) ** k * (1 - s) ** (n - k)
        r = lm / lb; worst[(n, k)] = min(worst.get((n, k), 9), r)
        assert lm >= lb - 1e-12 and lm <= (1 - s) ** n + 1e-12, (n, k, lm, lb)
print('min ratio lambda_min / bound per (n,k):', {kk: round(v, 4) for kk, v in sorted(worst.items())})
