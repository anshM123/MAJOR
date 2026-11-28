"""Static genus-0 versus covariant genus-0 four-boundary wormholes with equal singleton entropies H.

Plots the largest possible smallest pair entropy P = min_{i<j} E(ij):
static genus 0 (sharp, Palesi + monotonicity):  min{2H, sigma(H)};
covariant genus 0 (relatively re-marked pair):   2H for every H.
Usage: python3 fig_gap.py out.pdf
"""
import sys
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import brentq

def sigma(H):
    a = 2*np.cosh(H/2)
    roots = np.roots([1.0, -3.0, -6*a*a, -(a**4 + 4*a*a - 4)])
    x = max(r.real for r in roots if abs(r.imag) < 1e-9 and r.real > 0)
    return 2*np.arccosh(x/2)

Hc = brentq(lambda h: sigma(h) - 2*h, 1.0, 4.0, xtol=1e-15)
ac = 4/3 + 8/3*np.cos(np.arccos(5/32)/3)
assert abs(Hc - 2*np.arccosh(ac/2)) < 1e-12
dstar4 = brentq(lambda d: 2*4 - d - sigma(4 + d), 0.0, 2.0, xtol=1e-15)
print(f"H_c = {Hc:.15f}; sigma(4) = {sigma(4):.12f}; delta_*(4) = {dstar4:.15f}")

BLUE, ORANGE, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#d9d9d9"
mpl.rcParams.update({
    "font.family": "serif", "font.serif": ["CMU Serif", "DejaVu Serif"], "mathtext.fontset": "cm",
    "font.size": 8, "axes.labelsize": 8, "legend.fontsize": 7, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "axes.edgecolor": INK2, "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
    "text.color": INK, "axes.linewidth": 0.6, "pdf.fonttype": 42,
})

H = np.linspace(1e-3, 8.0, 800)
sig = np.array([sigma(h) for h in H])
stat = np.minimum(2*H, sig)

fig, ax = plt.subplots(figsize=(3.4, 2.35))
ax.fill_between(H, stat, 2*H, where=H >= Hc, color=BLUE, alpha=0.10, lw=0)
ax.plot(H, 4*H/3, ls=(0, (1, 2)), color=INK2, lw=0.8, label=r"asymptote $4H/3$")
ax.plot(H, 2*H, color=BLUE, lw=1.6, label=r"covariant genus 0: $2H$")
ax.plot(H, stat, color=ORANGE, lw=1.6, ls=(0, (5, 1.5)), label=r"static genus 0: $\min\{2H,\sigma(H)\}$")
# static genus one realises the star for H <= 2 H_c (double cover of the star at H/2)
m = (H >= Hc) & (H <= 2*Hc)
ax.plot(H[m], 2*H[m] + 0.9, color=INK2, lw=0.8)
for x in (Hc, 2*Hc):
    ax.plot([x, x], [2*x + 0.65, 2*x + 1.15], color=INK2, lw=0.8)
ax.text(1.5*Hc - 0.55, 3*Hc + 1.45, "static genus 1", fontsize=6.5, color=INK2, rotation=0, ha="right")
ax.axvline(Hc, color=INK2, lw=0.6, ls="--")
ax.plot([Hc], [2*Hc], "o", ms=3.5, color=INK, zorder=5)
ax.annotate(r"$H_c\approx2.457$", xy=(Hc, 2*Hc), xytext=(Hc + 0.35, 1.0), fontsize=7,
            arrowprops=dict(arrowstyle="-", lw=0.5, color=INK2))
# H = 4: distance delta_* to the static genus-0 region
ax.plot([4, 4], [sigma(4), 8], color=INK, lw=0.6)
ax.plot([4], [8], "o", ms=3.5, color=BLUE, zorder=5)
ax.plot([4], [sigma(4)], "o", ms=3.5, color=ORANGE, zorder=5)
ax.text(4.12, 6.55, r"$E_4$: excluded at static genus 0;" "\n" r"distance $\delta_*(4)\approx0.82$",
        fontsize=6.5, color=INK, va="center")
ax.set_xlim(0, 8); ax.set_ylim(0, 16.5)
ax.set_xlabel(r"singleton entropy $H=4G_N S(i)$")
ax.set_ylabel(r"largest smallest pair entropy $P$")
ax.grid(color=GRID, lw=0.4); ax.set_axisbelow(True)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
ax.legend(loc="upper left", frameon=False, handlelength=2.4)
fig.tight_layout(pad=0.3)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "fig_gap.pdf")
