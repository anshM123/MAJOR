"""SM figure: one end of the four-dimensional construction of Sec. S9.

Time-symmetric data h = dr^2 + f^2 dx^2 + v^2 dy^2 with q = f'/f + v'/v, d = f'/f - v'/v.
The Hamiltonian constraint with Lambda = -3 is q' = 3 - (3 q^2 + d^2)/4; we prescribe d(r)
and integrate q.  Pieces: product funnel of the core (d = q = sqrt3 tanh sqrt3 r), a short
transition that returns q to 0 exactly (overshoot amplitude tuned by bisection), the
constant-area neck (q = 0, d = 2 sqrt3), a transition that raises the mass to mu, and the
black-brane exterior (d = 0).  Units: core cuff-torus area A = 1.
Usage: python3 sm_fig4d.py [out.pdf]
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
import matplotlib.pyplot as plt
from style import *

S3 = np.sqrt(3.0)
DN = 2 * S3                     # neck value of d


def step(x):                    # C^infinity step, 0 for x<=0, 1 for x>=1
    x = np.clip(x, 0.0, 1.0)
    a = np.where(x > 0, np.exp(-1 / np.maximum(x, 1e-300)), 0.0)
    b = np.where(x < 1, np.exp(-1 / np.maximum(1 - x, 1e-300)), 0.0)
    return a / (a + b)


def bump(x):
    return np.where((x > 0) & (x < 1), np.exp(1 - 1 / np.maximum(1 - (2 * x - 1) ** 2, 1e-300)), 0.0)


R0, R1 = 0.15, 0.75             # funnel until R0; first transition on [R0, R1]


def profile(p, ell, lam):
    """d(r) for overshoot amplitude p, neck length ell, second-transition length lam."""
    r2 = R1 + ell

    def d(r):
        funnel = S3 * np.tanh(S3 * r)
        s = step((r - R0) / (R1 - R0))
        tr1 = (1 - s) * funnel + s * DN + p * bump((r - R0) / (R1 - R0))
        if r <= R1:
            return float(tr1)
        if r <= r2:
            return DN
        return float(DN * (1 - step((r - r2) / lam)))
    return d, r2


def integrate(d, r_end, max_step=2e-3):
    # y = (q, log f, log v)
    def rhs(r, y):
        dd = d(r)
        q = y[0]
        return [3 - (3 * q * q + dd * dd) / 4, (q + dd) / 2, (q - dd) / 2]
    h0 = 0.25                   # cuff length of the core; L = A/h0 with A = 1
    sol = solve_ivp(rhs, [0, r_end], [0.0, np.log(h0), np.log(1 / h0)], max_step=max_step,
                    rtol=1e-10, atol=1e-12, dense_output=True)
    return sol


def q_at(p, r):
    d, _ = profile(p, 0.0, 1.0)
    return integrate(d, r).y[0, -1]


# tune the overshoot so that q(R1) = 0 exactly
lo, hi = 0.0, 1.0
while q_at(hi, R1) > 0:
    hi *= 2
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if q_at(mid, R1) > 0:
        lo = mid
    else:
        hi = mid
P = 0.5 * (lo + hi)

ELL = 1.0                       # neck length
MU_TARGET = 3.0                 # brane mass parameter, in units A^{3/2}


def mass_after(lam):
    d, r2 = profile(P, ELL, lam)
    sol = integrate(d, r2 + lam + 0.2)
    q, lf, lv = sol.y[:, -1]
    a = np.exp((lf + lv) / 2)
    return a ** 3 * (1 - q * q / 4)


lo, hi = 0.05, 0.5
while mass_after(hi) < MU_TARGET:
    hi *= 1.5
for _ in range(40):
    mid = 0.5 * (lo + hi)
    if mass_after(mid) < MU_TARGET:
        lo = mid
    else:
        hi = mid
LAM = 0.5 * (lo + hi)

d, r2 = profile(P, ELL, LAM)
REND = r2 + LAM + 1.2
sol = integrate(d, REND)
r = np.linspace(0, REND, 1500)
q, lf, lv = sol.sol(r)
dd = np.array([d(x) for x in r])
area = np.exp(lf + lv)          # a^2 / A
mass = area ** 1.5 * (1 - q * q / 4)
res = np.gradient(q, r) - (3 - (3 * q * q + dd * dd) / 4)

if __name__ == "__main__":
    print("overshoot amplitude p = %.6f, q(R1) = %.2e" % (P, sol.sol(R1)[0]))
    print("neck: area/A = %.6f, mass = %.6f; final mass = %.6f (target %.1f), second transition length %.4f"
          % (area[np.searchsorted(r, R1 + 0.5)], mass[np.searchsorted(r, R1 + 0.5)], mass[-1], MU_TARGET, LAM))
    print("min q on (0, end] = %.3e ; max |constraint residual| (finite differences) = %.1e" % (q[1:].min(), np.abs(res[2:-2]).max()))
    print("log(f/v) change along the end = %.4f" % ((lf - lv)[-1] - (lf - lv)[0]))

    fig, axs = plt.subplots(2, 1, figsize=(3.4, 3.6), sharex=True, gridspec_kw={"hspace": 0.12})
    ax = axs[0]
    ax.plot(r, dd / DN, color=C_COV, label=r"$d/(2\sqrt{3})$")
    ax.plot(r, q / 2, color=C_STATIC, label=r"$q/2$")
    ax.axhline(0, color=C_GREY, lw=0.5)
    ax.set_ylim(-0.15, 2.05)
    ax.set_ylabel("shape and expansion")
    ax.legend(loc="upper right", frameon=False, ncol=2)
    ax = axs[1]
    ax.plot(r, area, color=C_MATTER, label=r"cross-section area $a^2/A$")
    ax.plot(r, mass, color="#444444", ls=(0, (3, 1.5)), label=r"mass function $m/A^{3/2}$")
    ax.set_ylim(0, 4.2)
    ax.set_xlabel(r"proper distance $r$ from the core")
    ax.legend(loc="upper left", frameon=False)
    for a_ in axs:
        a_.axvspan(R1, r2, color=C_GREY, alpha=0.12, lw=0)
        a_.set_xlim(0, REND)
    axs[0].text(0.5 * (R1 + r2), 1.6, "neck", ha="center", fontsize=7, color="#555555")
    axs[0].text(REND - 0.05, 0.05, "black brane", ha="right", va="bottom", fontsize=7, color="#555555")
    fig.savefig(sys.argv[1] if len(sys.argv) > 1 else "sm_fig4d.pdf")
