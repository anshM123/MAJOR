import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import torch, math
from core import *
g = torch.Generator().manual_seed(1)
# D^A^2 + D^B^2 = D^2
err = 0
for d in [2, 3, 4]:
    for _ in range(20):
        x = crandn(d, d, gen=g); y = crandn(d, d, gen=g)
        err = max(err, abs(DAsq(x, y) + DBsq(x, y) - Dsq(x, y)).item())
print('DA^2+DB^2-D^2 max err', err)
# Bell frame known value at t=2/3: u0=v1=phi+, u1=v0=psi+  -> sum|z| = 10/9, slack 2/9 (AUDIT1 / SV notes)
s = 1 / math.sqrt(2)
phip = torch.zeros(3, 3, dtype=CD); phip[0, 0] = s; phip[1, 1] = s
psip = torch.zeros(3, 3, dtype=CD); psip[0, 1] = s; psip[1, 0] = s
t = 2 / 3
ld, lt, r = amah_terms(phip, [psip], psip, [phip], t)
print('Bell frame: LHS', ld.item(), '(10/9=', 10 / 9, ') slack', (r - ld).item(), '(2/9=', 2 / 9, ')')
# e = t E^A + t E^B + t^2 E^AB equals <xy|H - I|xy> with H = prod((1+t)I - t F_j)
x = crandn(3, 3, gen=g); y = crandn(3, 3, gen=g); T = two(x, y)
HT = (1 + t) * T - t * FA(T); HT = (1 + t) * HT - t * FB(HT)
e_direct = ip(T, HT - T).real
e_split = t * E('A', x, y) + t * E('B', x, y) + t * t * E('AB', x, y)
print('e split err', (e_direct - e_split).abs().item())
# t^{|S|} zeta_S equals definition z_S via R_S? check z_A by explicit matrices for d=2
