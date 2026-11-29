import sys, numpy as np, matplotlib.pyplot as plt
from matplotlib.patches import Ellipse, Circle, FancyArrowPatch
from style import *
def body(ax, fill="#f3f0ea"):
    t = np.linspace(0, 2*np.pi, 400)
    r = 1 + 0.10*np.cos(4*t)
    x, y = 1.25*r*np.cos(t + np.pi/4), 1.0*r*np.sin(t + np.pi/4)
    ax.fill(x, y, color=fill, zorder=1); ax.plot(x, y, color="#444444", lw=0.9, zorder=2)
    corners = [(-1.05, 0.85), (1.05, 0.85), (-1.05, -0.85), (1.05, -0.85)]
    for (cx, cy) in corners:
        ax.add_patch(Circle((cx, cy), 0.27, facecolor="#222222", edgecolor="none", zorder=3))
    return corners
def handle(ax, x, y, s=1.0):
    ax.add_patch(Ellipse((x, y), 0.46*s, 0.22*s, facecolor="white", edgecolor="#444444", lw=0.8, zorder=4))
    tt = np.linspace(0.15*np.pi, 0.85*np.pi, 50)
    ax.plot(x + 0.2*s*np.cos(tt), y - 0.02*s - 0.07*s*np.sin(tt), color="#444444", lw=0.6, zorder=5)
def frame(ax, title, foot, color):
    ax.set_xlim(-1.75, 1.75); ax.set_ylim(-1.75, 1.45); ax.set_aspect("equal"); ax.axis("off")
    ax.text(0, 1.38, title, ha="center", va="bottom", fontsize=8, color=color, fontweight="bold")
    ax.text(0, -1.42, foot, ha="center", va="top", fontsize=7.2, color="#333333", linespacing=1.25)
fig, axs = plt.subplots(1, 3, figsize=(7.0, 2.45), gridspec_kw={"wspace": 0.05})
ax = axs[0]; body(ax)
for (x, y) in [(-0.42, 0.18), (0.42, 0.18), (0.0, -0.32)]:
    handle(ax, x, y)
frame(ax, "time-symmetric, vacuum", "handles grow with entropy:\n" + r"$g \gtrsim 0.35\times 6S/c$", C_STATIC)
ax = axs[1]; body(ax)
for sgn, yy in [(1, 0.32), (-1, -0.32)]:
    a = FancyArrowPatch((-0.55*sgn, yy), (0.55*sgn, yy), connectionstyle=f"arc3,rad={0.45*sgn}",
                        arrowstyle="-|>", mutation_scale=9, lw=1.1, color=C_COV, zorder=5)
    ax.add_patch(a)
frame(ax, "evolving in time, vacuum", "same entanglement,\nno handles", C_COV)
ax = axs[2]; body(ax, fill="#eef3e6")
rng = np.random.default_rng(3)
pts = rng.uniform(-0.85, 0.85, size=(170, 2))
keep = [p for p in pts if all(np.hypot(p[0]-cx, p[1]-cy) > 0.42 for cx, cy in [(-1.05, .85), (1.05, .85), (-1.05, -.85), (1.05, -.85)])]
keep = np.array(keep); ax.scatter(keep[:, 0], keep[:, 1], s=2.2, color=C_MATTER, zorder=4, lw=0)
frame(ax, "time-symmetric, with matter", "no handles; one handle\n" + r"is traded for energy $\approx c/3$", C_MATTER)
fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "fig1_concept.pdf")
