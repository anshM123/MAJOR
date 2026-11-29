"""SM figure: bounds on the peak density q = 8 pi G sup rho needed for a genus-zero
time-symmetric realization of the star E_H (Sec. S7).

  upper (dust construction):           q = 1 - H_c^2/H^2
  lower (a) Schwarz-Yau + Palesi:      q >= 1 - sigma(H)^2 / (4 H^2)
  lower (b) collision radius r_* :     q >= 1 - kappa^2,  kappa sinh(r_* kappa) = pi/H   (r_* = 0.396)
  lower (c) budget, Eq. (1) at D = 0:  q >= (H/pi - 1) / (H/pi - 1 + sqrt 2)
The dashed curve of Fig. 3 of the Letter is the maximum of (a) and (c).
Usage: python3 sm_fig_qmin.py [out.pdf]
"""
import sys
import numpy as np
from scipy.optimize import brentq
import matplotlib.pyplot as plt
from style import *

Hc = 2.4572833079089995
RSTAR = 0.396


def sigma(H):
    a = 2 * np.cosh(H / 2)
    r = np.roots([1, -3, -6 * a * a, -(a ** 4 + 4 * a * a - 4)])
    x = max(z.real for z in r if abs(z.imag) < 1e-9)
    return 2 * np.arccosh(x / 2)


def q_schwarz(H):
    return max(0.0, 1 - sigma(H) ** 2 / (4 * H * H))


def q_collar(H):
    k = brentq(lambda k: k * np.sinh(RSTAR * k) - np.pi / H, 1e-9, 50)
    return max(0.0, 1 - k * k)


def q_budget(H):
    x = H / np.pi - 1
    return max(0.0, x / (x + np.sqrt(2)))


def q_dust(H):
    return 0.0 if H <= Hc else 1 - Hc ** 2 / H ** 2


H = np.linspace(0.3, 40, 900)
up = np.array([q_dust(h) for h in H])
qa = np.array([q_schwarz(h) for h in H])
qb = np.array([q_collar(h) for h in H])
qc = np.array([q_budget(h) for h in H])

if __name__ == "__main__":
    for h in (5, 10, 20, 40, 100):
        print("H=%5.1f  dust %.4f  schwarz %.4f  collar %.4f  budget %.4f" % (h, q_dust(h), q_schwarz(h), q_collar(h), q_budget(h)))
    fig, ax = plt.subplots(figsize=(3.4, 2.4))
    ax.fill_between(H, np.maximum.reduce([qa, qb, qc]), up, color=C_MATTER, alpha=0.15, lw=0)
    ax.plot(H, up, color=C_MATTER, lw=1.3, label="dust wormhole (construction)")
    ax.plot(H, qc, color="#333333", lw=1.1, label="budget, Eq. (1) with $D=0$")
    ax.plot(H, qa, color=C_STATIC, lw=1.0, ls=(0, (3, 1.5)), label="Schwarz lemma + Palesi")
    ax.plot(H, qb, color=C_COV, lw=1.0, ls=(0, (1, 1.2)), label=r"collision radius $r_*=0.396$")
    ax.axhline(1, color=C_GREY, lw=0.6, ls=":")
    ax.set_xlim(0, 40)
    ax.set_ylim(0, 1.25)
    ax.set_xlabel(r"entropy per black hole, $6S/c$")
    ax.set_ylabel(r"peak density, $8\pi G\rho_{\max}$")
    ax.legend(loc="lower right", frameon=False, fontsize=6.3)
    ax.text(0.6, 1.03, r"critical density", ha="left", va="bottom", fontsize=6.5, color=C_GREY)
    fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "sm_fig_qmin.pdf")
