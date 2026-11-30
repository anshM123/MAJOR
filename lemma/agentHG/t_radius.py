"""(c): certified radius around the product minimiser P0 = span{|0>,|1>} (x) |0^{n-1}>.
Path P_d = span{b1, cos d b2 + sin d e}, e a unit vector orthogonal to P0 (random or W-type).
Reports the largest d on a grid with slack > 0 for d_J, d_1 and for the spectral (alignment-free) Weyl bound."""
import sys, math, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentHG')
from hglib import *
torch.set_num_threads(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
s = 0.4
nmax = int(sys.argv[1])
grid = [10 ** (-4 + 0.05 * k) for k in range(81)]   # 1e-4 .. 1
for n in range(int(sys.argv[3]) if len(sys.argv) > 3 else 3, nmax + 1):
    N = 3 ** n; e3 = torch.eye(3, dtype=CD)
    b1 = kron_list([e3[0]] * n); b2 = kron_list([e3[1]] + [e3[0]] * (n - 1))
    B0 = torch.stack([b1, b2], 1); mu = 0.2 * 0.6 ** (n - 1)
    g = torch.Generator().manual_seed(n)
    dirs = {}
    r = rnd((N,), g); r = r - B0 @ (B0.conj().T @ r); dirs['random'] = r / torch.linalg.vector_norm(r)
    W = sum(kron_list([e3[1]] + [e3[0]] * (j - 1) + [e3[1]] + [e3[0]] * (n - 1 - j)) for j in range(1, n))
    dirs['W-type'] = W / torch.linalg.vector_norm(W)
    # 'thick': excite site 2 into level 2 on both frame vectors (leaves qubit class)
    t2 = kron_list([e3[0], e3[2]] + [e3[0]] * (n - 2)) + kron_list([e3[1], e3[2]] + [e3[0]] * (n - 2))
    dirs['level-2'] = t2 / torch.linalg.vector_norm(t2)
    if n <= 6:
        ev0 = torch.linalg.eigvalsh(Gmat(B0, n, s))
    for name, e in dirs.items():
        last = {'J': 0, '1': 0, 'Wspec': 0}; mmin = 1e9
        for d in grid:
            B = torch.stack([b1, math.cos(d) * b2 + math.sin(d) * e], 1)
            dJ = Jsum(B, B0, n, s); d1 = trace_dist(B, B0)
            if mu - dJ > 0: last['J'] = d
            if mu - d1 > 0: last['1'] = d
            if n <= 6 and d in grid[::4]:
                ev = torch.linalg.eigvalsh(Gmat(B, n, s)); mmin = min(mmin, ev[0].item())
                spec = (ev - ev0).abs().max().item()
                if mu - spec > 0: last['Wspec'] = d
        print(f"n={n} dir={name:7s} c_ref=mu_n={mu:.5f} largest certified angle: d_J {last['J']:.2e}  d_1 {last['1']:.2e}  "
              f"spectral-Weyl(upper bd) {last['Wspec']:.2e}   | true min_d m(P_d) on grid = {mmin:.5f}", flush=True)
