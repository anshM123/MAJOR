"""Thinning weights for MON: g_w(m) = 2^-m sum_k C(m,k) w(k), w(k) = c1(k)((d-1)n + 2k), 1 <= m <= n (exact rationals).
If g_w(m) >= 0 for all m <= n, the Theorem-P argument proves MON_{n,d} on every plane containing a product vector.
Closed form (m >= 2): g_w(m) = (d-1)n (t + (-t)^m) + m (t - lam (-t)^(m-1)); g_w(1) = 0  (checked below).
Positivity: even m: both terms > 0.  odd m >= 3, n >= m, d >= 2:  g_w(m) >= m[2t - t^(m-1)(t+lam)] = m[4/3 - 3(2/3)^(m-1)] >= 0.  usage: python3 -I thinmon.py"""
from fractions import Fraction as Fr
from math import comb
t = Fr(2, 3); lam = 1+2*t
def c1(k): return (-1)**k*(lam**k-1) + (2*t if k % 2 else 0)
okform = True; worst = None
for d in (2, 3, 4, 5):
    for n in range(1, 61):
        for m in range(1, n+1):
            g = sum(comb(m, k)*c1(k)*((d-1)*n+2*k) for k in range(m+1))/Fr(2**m)
            cf = (d-1)*n*(t+(-t)**m) + m*(t - lam*(-t)**(m-1)) if m >= 2 else Fr(0)
            okform &= (g == cf)
            if worst is None or g < worst[0]: worst = (g, d, n, m)
print(f'[THINMON] closed form exact for d=2..5, n<=60: {okform};  min g_w(m) = {worst[0]} = {float(worst[0]):.4f} at (d,n,m) = {worst[1:]}')
lowb = all(m*(Fr(4, 3) - 3*Fr(2, 3)**(m-1)) >= 0 for m in range(3, 400, 2)) and all(2*t - t**(m-1)*(t+lam) == Fr(4, 3) - 3*Fr(2, 3)**(m-1) for m in range(3, 50, 2))
print(f'[THINMON2] odd m: lower bound m[4/3 - 3(2/3)^(m-1)] >= 0 for m = 3..399 and identity 2t - t^(m-1)(t+lam) = 4/3 - 3(2/3)^(m-1): {lowb}')
