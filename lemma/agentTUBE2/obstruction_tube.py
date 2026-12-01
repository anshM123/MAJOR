"""Points INSIDE a fixed tube where the cubic dominates the quadratic, in the factorised sign-flip family
(obstruction.py).  For |t||theta|_F = delta we print t^2Q2, t^3Q3, t^4Q4 (units mu), F/mu, R/mu-1 = F/(mu|C|^2),
and d_up from the best symmetric product a = (cos u, sin u, 0)^{(x)m} (d <= d_up; exact cone overlap, alpha = 1)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from obstruction import Qs
x = 0.10799; eps = np.sqrt(x)
for m in (50, 100, 200, 300):
    Q2, Q3, Q4, N2 = Qs(eps, m)
    for delta in (0.05, 0.1, 0.2):
        t = -np.sign(Q3) * delta / np.sqrt(N2)
        F = t * t * Q2 + t ** 3 * Q3 + t ** 4 * Q4
        pn2 = 1 + t * t * ((1 + x) ** m - 1)
        C2 = pn2 * pn2            # |C|^2 = |p|^2|q|^2 (|P/sqrt2| = 1), |q| = |p|
        us = np.linspace(-0.6, 0.6, 24001)
        c, sn = np.cos(us), np.sin(us)
        ap = c ** m + t * ((c + eps * sn) ** m - c ** m)
        aq = c ** m + t * ((c - eps * sn) ** m - c ** m)
        beta2 = np.max((ap * aq) ** 2) / C2
        d2 = 1 - beta2
        print(f"m={m:3d} delta={delta:.2f}: t^2Q2={t*t*Q2:9.4g} t^3Q3={t**3*Q3:10.4g} t^4Q4={t**4*Q4:9.4g} "
              f"| cubic/quadratic={abs(t*Q3/Q2):7.3f} | R/mu-1={F/C2:.4g}  d_up={np.sqrt(d2):.4f}  (R/mu-1)/d_up^2={F/C2/d2:.4f}")
