"""Exact ratio r = -Q/sqrt(SS') on the GHZ+-_m (x) |0>^{n-m} frames, for T1 and MON (rational arithmetic).
S = S' = 2^-m sum_{k even>=2} C(m,k) w(k),  Q = 2^-m sum_{k odd} C(m,k) w(k).  F(Pi/2) = (S+Q)/2.
usage: python3 -I ghzratio.py  -> ghzratio.out"""
from fractions import Fraction as Fr
from math import comb
t = Fr(2, 3); lam = 1+2*t
def c1(k): return (-1)**k*(lam**k-1) + (2*t if k % 2 else 0)
for d in (2, 3):
    print(f'--- d = {d}')
    for n in list(range(3, 13)) + [16, 20, 30, 50]:
        best = None
        for m in range(2, n+1):
            for name, w in [('MON', lambda k: c1(k)*((d-1)*n+2*k)), ('T1', lambda k: c1(k))]:
                S = sum(comb(m, k)*w(k) for k in range(2, m+1, 2)); Q = sum(comb(m, k)*w(k) for k in range(1, m+1, 2))
                r = -Q/S
                if name == 'MON' and (best is None or r > best[0]): best = (r, m, (S+Q)/2**m/2)
        print(f'n={n:3d}: MON max_m r_GHZ = {float(best[0]):.6f} at m={best[1]}  (MON(Pi/2) = {float(best[2]):+.4e})')
