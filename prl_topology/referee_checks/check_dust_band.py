"""Referee check (Prop S37 / Sec. S7.1): where is the would-be BTZ bifurcation circle relative to the
dust band?  In the band (Fermi coordinate 0<=r<=W from the cuff) f'' = -kappa f, f'(0)=0, with kappa
interpolating monotonically from -1/s^2 to -1.  Beyond the band the funnel is f = (L/2pi) cosh(r - r*).
Radial null rays of ds^2 = -dt^2 + cos^2 t h obey dsigma = +- dtau (tau = conformal time) for ANY h,
so an outgoing ray launched at t=0 from r0 in (r*, W) stays outside the would-be BTZ horizon ray from
r*: dust initially in (r*, W) is outside the exterior's event horizon (not hidden), although its
crunch is. r* > 0 means part of the dust lies outside the horizon at t = 0.
"""
import numpy as np
from scipy.integrate import solve_ivp
def rstar(s, W, H=2.457283307908998*2):
    kap = lambda r: -1/s**2 + (-1 + 1/s**2)*min(r/W, 1.0)
    sol = solve_ivp(lambda r, y: [y[1], -kap(r)*y[0]], [0, W], [H/(2*np.pi), 0.0], rtol=1e-12, atol=1e-14)
    f, fp = sol.y[0, -1], sol.y[1, -1]
    L = 2*np.pi*np.sqrt(f**2 - fp**2)
    return W - np.arctanh(fp/f), L/H
for s in [1.5, 2, 4]:
    for W in [0.01, 0.3, 1, 3]:
        rs, LH = rstar(s, W)
        print(f"s={s}, W={W}: r*={rs:.4f}  (band fraction outside horizon {(W-rs)/W:.2f}),  L_inf/H={LH:.4f}")
