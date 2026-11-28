"""Check of the Hamilton-Jacobi (edge first-law) formula  dS_ren = -d * sum_edges <a, dX>  in AdS_{d+1}.

Strip of width l in Poincare AdS_{d+1}: profile x(z) with x' = s^{d-1}/sqrt(1-s^{2(d-1)}), s = z/z*.
Near the boundary x = l/2 - z^d/(d z*^{d-1}) + ..., so the outward z^d coefficient is a_n = -1/(d z*^{d-1}).
Moving each edge outward by dl/2:  predicted  dS_ren/dl = 2 * (1/2) * (-d) * a_n = 1/z*^{d-1}  (per unit transverse
volume, renormalised by subtracting the edge divergence 2/((d-2) eps^{d-2})).
Lorentz covariance of the pairing (boosted strips) is then automatic: S depends on sqrt(dx^2-dt^2).
Run: python3 -I hj_strip.py
"""
import numpy as np
from scipy.integrate import quad

def width(zs, d):
    return 2 * zs * quad(lambda s: s**(d - 1) / np.sqrt(1 - s**(2 * (d - 1))), 0, 1)[0]

def Sren(zs, d):
    # A = 2 int_eps^zs dz z^{-(d-1)} / sqrt(1-s^{2(d-1)}) ; subtract 2 int_eps^inf z^{-(d-1)} dz
    f = lambda s: (1 / np.sqrt(1 - s**(2 * (d - 1))) - 1) / s**(d - 1)
    I = quad(f, 0, 1, limit=200)[0]
    return 2 * zs**(2 - d) * (I - 1 / (d - 2))

for d in (3, 4, 5):
    for zs in (0.7, 1.0, 1.6):
        h = 1e-5
        dS = (Sren(zs + h, d) - Sren(zs - h, d)) / (width(zs + h, d) - width(zs - h, d))
        # numerical z^d coefficient of the profile near the boundary
        z = 1e-2 * zs
        xdev = quad(lambda t: (t / zs)**(d - 1) / np.sqrt(1 - (t / zs)**(2 * (d - 1))), 0, z)[0]
        a_n = -xdev / z**d
        print(f'd={d} z*={zs}: dS_ren/dl = {dS:.6f}; from z^d coefficient -d*a_n = {-d * a_n:.6f}; 1/z*^(d-1) = {zs**(1-d):.6f}')
