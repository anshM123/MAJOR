"""local searches from structured starts.  usage: python local.py n mode start eps nstart seed [gap]
start: onex (random orthonormal u,w one-excitation family, an equality family), sec1 (n=4), rand"""
import sys, numpy as np, torch
from tfp import search
from analyse import onex, analyse, word
n, mode, start, eps, ns, seed = int(sys.argv[1]), sys.argv[2], sys.argv[3], float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
gap = float(sys.argv[7]) if len(sys.argv) > 7 else None
rng = np.random.default_rng(seed)
res = []
for st in range(ns):
    if start == 'onex':
        Q = np.linalg.qr(rng.standard_normal((n, 2)))[0]; z, b, a, v = onex(Q[:, 0], Q[:, 1])
        if gap is not None: z = z * np.sqrt(1 / gap); a = a * np.sqrt(gap)
    elif start == 'sec1':
        e = [word([1 if j == i else 0 for j in range(n)]) for i in range(n)]; h = [word([0 if j == i else 1 for j in range(n)]) for i in range(n)]
        z = (e[0] + e[1]) / np.sqrt(2); a = (e[2] + e[3]) / np.sqrt(2); b = (h[2] + h[3]) / np.sqrt(2); v = -(h[0] + h[1]) / np.sqrt(2)
    p0 = torch.zeros(4, 3 ** n, 2)
    if start == 'rand': z = b = a = v = np.zeros(3 ** n)
    for k, x in enumerate((z, b, a, v)): p0[k, :, 0] = torch.tensor(np.real(x)); p0[k, :, 1] = torch.tensor(np.imag(x))
    if start == 'rand': p0 = None
    out = search(n, mode, 1, seed * 100 + st, orth=True, gap=gap, p0=p0, eps=eps, lams=((1e4, 1e6, 1e8) if (eps < 0.1 and p0 is not None) else (1e2, 1e4, 1e6, 1e8)), iters=300)
    for o in out:
        p = o['p']; z, b, a, v = [(p[k, :, 0] + 1j * p[k, :, 1]).numpy() for k in range(4)]
        r = analyse(z, b, a, v, n); r['p'] = p; res.append(r)
torch.save(res, f'loc_{mode}_{n}_{start}_{eps}_{seed}_{gap}.pt')
