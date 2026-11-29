import sys, numpy as np, matplotlib.pyplot as plt
from scipy.optimize import brentq
from style import *
Hc = 2.4572833079089995; RSTAR = 0.396
def sigma(H):
    a = 2*np.cosh(H/2)
    r = np.roots([1, -3, -6*a*a, -(a**4 + 4*a*a - 4)])
    x = max(z.real for z in r if abs(z.imag) < 1e-9)
    return 2*np.arccosh(x/2)
def q_lower(H):
    if H <= Hc: return 0.0
    a = 1 - sigma(H)**2/(4*H*H)          # Schwarz-Yau comparison with Palesi's bound
    x = H/np.pi - 1                       # Eq. (1) with D = 0, g = 0, n = 4
    b = x/(x + np.sqrt(2)) if x > 0 else 0.0
    return max(0.0, a, b)
def q_upper(H):
    return 0.0 if H <= Hc else 1 - Hc**2/H**2
H = np.linspace(0.5, 40, 800)
lo = np.array([q_lower(h) for h in H]); up = np.array([q_upper(h) for h in H])
fig, ax = plt.subplots(figsize=(3.4, 2.25))
ax.fill_between(H, lo, up, color=C_MATTER, alpha=0.18, lw=0)
ax.plot(H, up, color=C_MATTER, lw=1.3, label="explicit dust wormhole")
ax.plot(H, lo, color=C_MATTER, lw=1.1, ls=(0, (3, 1.5)), label="lower bound")
ax.axhline(1, color=C_GREY, lw=0.6, ls=":")
ax.text(39.5, 1.025, r"critical density $8\pi G\rho=1$", ha="right", va="bottom", fontsize=6.5, color=C_GREY)
ax.set_xlim(0, 40); ax.set_ylim(0, 1.14)
ax.set_xlabel(r"entropy per black hole, $6S/c$")
ax.set_ylabel(r"peak matter density, $8\pi G\rho_{\max}$")
ax.legend(loc="lower right", frameon=False)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "fig3_matter.pdf")
