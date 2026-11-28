"""Check of the second-order decomposition  S_HRT = RT[induced metric of Sigma_0] + T_2 + O(eps^4)
in an exactly solvable case: planar rotating BTZ with r_+ = 1, r_- = delta (time-odd at O(delta)).

 * exact HRT length (renormalised by -2 log r_c):  log[(beta+ beta-/pi^2) sinh(pi L/beta+) sinh(pi L/beta-)],
   beta_pm = 2 pi/(r_+ -+ r_-);
 * RT on the t=0 slice, metric dr^2/f + r^2 dx^2, f=(r^2-1)(r^2-delta^2)/r^2, by quadrature;
 * T_2 = (1/2) Int ds (w(T)+k)^2/N^2 on the STATIC geodesic, w = g_tx dx = -delta dx, N^2 = r^2-1,
   k fixed by Int tau' ds = 0 (anchored ends).  Derived in CONE3D_MAXIMIN.md section 3.1.
Prediction: [S_HRT - RT_slice]/delta^2 -> T_2/delta^2 as delta -> 0.
Run: python3 -I btz_second_order.py
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

def exact(L, dl):
    bp, bm = 2*np.pi/(1-dl), 2*np.pi/(1+dl)
    return np.log(bp*bm/np.pi**2*np.sinh(np.pi*L/bp)*np.sinh(np.pi*L/bm))

def slice_geo(rs, dl, rc=1e6):
    # substitution r = rs cosh(u) removes the turning-point singularity
    f = lambda r: (r*r-1)*(r*r-dl*dl)/(r*r)
    uc = np.arccosh(rc/rs)
    Lx = 2*quad(lambda u: rs/(rs*np.cosh(u)*np.sqrt(f(rs*np.cosh(u)))), 0, uc, limit=400, epsabs=1e-13, epsrel=1e-13)[0]
    # length: dl/du = r/sqrt f ; subtract 1 (since r/sqrt f -> 1) analytically
    g = lambda u: (rs*np.cosh(u))/np.sqrt(f(rs*np.cosh(u))) - 1.0
    ell = 2*(quad(g, 0, uc, limit=400, epsabs=1e-13, epsrel=1e-13)[0] + uc)
    return Lx, ell - 2*np.log(rc)

def rt_slice(L, dl):
    rs = brentq(lambda rs: slice_geo(rs, dl)[0]-L, 1+1e-9, 1e4, xtol=1e-14)
    return slice_geo(rs, dl)[1], rs

def T2(L):
    # static geodesic, delta=0: parametrise by u, r = rs cosh u, ds = r/sqrt(f) du, dx/ds = rs/r^2
    rs = rt_slice(L, 0.0)[1]
    r = lambda u: rs*np.cosh(u)
    ds = lambda u: r(u)/np.sqrt(r(u)**2-1)
    wT = lambda u: -rs/r(u)**2          # per unit delta
    invN2 = lambda u: 1/(r(u)**2-1)
    I = lambda fn: 2*quad(lambda u: fn(u)*ds(u), 0, 40.0, limit=400, epsabs=1e-15)[0]
    # tau' is even in s here only if w(T)+k ... by (t,x)->(-t,-x) symmetry tau is odd: Int tau' = 0 automatically?
    # tau' = (wT + k)/N^2 is even in s, so Int tau' ds = 0 fixes k:
    k = -I(lambda u: wT(u)*invN2(u))/I(invN2)
    return 0.5*I(lambda u: (wT(u)+k)**2*invN2(u))

for L in [0.5, 1.0, 2.0, 4.0]:
    t2 = T2(L)
    print(f"L={L}:  predicted T_2/delta^2 = {t2:.8f}")
    for dl in [0.04, 0.02, 0.01]:
        diff = exact(L, dl) - rt_slice(L, dl)[0]
        print(f"    delta={dl}: [S_HRT - RT_slice]/delta^2 = {diff/dl**2:.8f}")
