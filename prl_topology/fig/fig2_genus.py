import sys, numpy as np, matplotlib.pyplot as plt
from style import *
Hc = 2.4572833079089995
SEEDS = [(Hc, 1), (5.03, 2), (7.527, 3)]   # (certified star scale, |chi| per cover sheet / 2) -> genus k*N-1
def lower(H):
    if H <= Hc: return 0
    r = H/(6*np.arcsinh(0.5*np.tanh(H/2)))
    return max(0, int(np.ceil(r - 1e-12)) - 1)
def upper(H):
    best = 10**9
    for h, k in SEEDS:
        N = int(np.ceil(H/h - 1e-12)); best = min(best, k*N - 1)
    return best
def stairs(ax, H, g, **kw):
    ax.step(H, g, where="post", **kw)
Hs = np.linspace(0.01, 60, 6000)
lo = np.array([lower(h) for h in Hs]); up = np.array([upper(h) for h in Hs])
fig, axs = plt.subplots(2, 1, figsize=(3.4, 4.1), gridspec_kw={"height_ratios": [1.35, 1], "hspace": 0.42})
ax = axs[0]
ax.fill_between(Hs, lo, up, step="post", color=C_STATIC, alpha=0.18, lw=0)
stairs(ax, Hs, up, color=C_STATIC, lw=1.0, label="static: explicit construction")
stairs(ax, Hs, lo, color=C_STATIC, lw=1.0, ls=(0, (3, 1.5)), label="static: lower bound")
ax.plot([0, 60], [0, 0], color=C_COV, lw=1.6, label="time-dependent: genus 0")
ax.set_xlim(0, 60); ax.set_ylim(-0.8, 25)
ax.set_xlabel(r"entropy per black hole, $6S/c$"); ax.set_ylabel("minimum number of handles")
ax.legend(loc="upper left", frameon=False, handlelength=2.2)
ax.text(0.015, 1.02, "(a)", transform=ax.transAxes, fontweight="bold", va="bottom")
ax = axs[1]
Hz = np.linspace(0.01, 10, 4000)
loz = np.array([lower(h) for h in Hz]); upz = np.array([upper(h) for h in Hz])
ax.fill_between(Hz, loz, upz, step="post", color=C_STATIC, alpha=0.18, lw=0)
stairs(ax, Hz, upz, color=C_STATIC, lw=1.0)
stairs(ax, Hz, loz, color=C_STATIC, lw=1.0, ls=(0, (3, 1.5)))
ax.plot([0, 10], [0, 0], color=C_COV, lw=1.6)
for x in (Hc, 5.74013):
    ax.axvline(x, color=C_GREY, lw=0.5, ls=":")
ax.text(Hc + 0.12, 3.45, r"$2.457$", fontsize=6.5, color=C_GREY)
ax.text(5.74013 + 0.12, 3.45, r"$5.740$", fontsize=6.5, color=C_GREY)
ax.set_xlim(0, 10); ax.set_ylim(-0.4, 4.0); ax.set_yticks([0, 1, 2, 3, 4])
ax.set_xlabel(r"entropy per black hole, $6S/c$"); ax.set_ylabel("handles")
ax.text(0.015, 1.02, "(b)", transform=ax.transAxes, fontweight="bold", va="bottom")
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "fig2_genus.pdf")
