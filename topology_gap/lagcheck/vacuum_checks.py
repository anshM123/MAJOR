"""Independent checks of Section 1 (vacuum, curvature -1) of DERIVATIONS_SUMMARY.md.

Hyperboloid model, signature (+,-,-).  A(t) = (cosh t, sinh t, 0); B = boost of A along the
common perpendicular by d:  B(s) = (cosh d cosh s, sinh s, sinh d cosh s).
"""
import math
import numpy as np
import mpmath as mp
from scipy.optimize import brentq, linprog
from scipy.integrate import quad

mp.mp.dps = 90
r0 = math.asinh(1.0)
SEP = "-" * 78


def mink(x, y):
    return x[0] * y[0] - x[1] * y[1] - x[2] * y[2]


def hdist(x, y):
    return math.acosh(max(1.0, mink(x, y)))


def P(t, r):           # Fermi coordinates about A
    return np.array([math.cosh(r) * math.cosh(t), math.cosh(r) * math.sinh(t), math.sinh(r)])


def Bpt(s, d):
    return np.array([math.cosh(d) * math.cosh(s), math.sinh(s), math.sinh(d) * math.cosh(s)])


def dist_to_B(x, d):   # sinh dist = |<x, n_B>|, n_B = (sinh d, 0, cosh d)
    return math.asinh(abs(math.sinh(d) * x[0] - math.cosh(d) * x[2]))


def kb(b):
    return math.exp(-b)


def d_of_b(b):
    return 2 * math.asinh(math.exp(-b))


def w_of_b(b):
    return math.asinh(math.sqrt((math.exp(2 * b) - 1) / 2))


def L_closed(b):       # exact one-sided loss, from int sinh(artanh(tanh q cosh u)) = arcsin(sinh u sinh q)
    b = mp.mpf(b)
    return float(2 * mp.asinh(mp.sqrt((mp.e ** (2 * b) - 1) / 2)) - 2 * mp.asin(mp.sqrt((1 - mp.e ** (-2 * b)) / 2)))


print(SEP)
print("1. Bisector formula  tanh r_d(t) = tanh(d/2) cosh t")
err = 0
for d in [0.2, 0.7, 1.2, 1.7]:
    tmax = math.acosh(1 / math.tanh(d / 2))
    for t in np.linspace(-0.95 * tmax, 0.95 * tmax, 9):
        r = brentq(lambda r: r - dist_to_B(P(t, r), d), 1e-12, 30)
        err = max(err, abs(r - math.atanh(math.tanh(d / 2) * math.cosh(t))))
print("   max |r_numeric - formula| =", err)

print(SEP)
print("2. w(b) = arsinh sqrt((e^{2b}-1)/2) solves r_d(w) = r0")
err = 0
for b in [1e-4, 0.01, 0.3, 1, 3]:
    d = d_of_b(b)
    w = brentq(lambda t: math.tanh(d / 2) * math.cosh(t) - math.tanh(r0), 0, math.acosh(1 / math.tanh(d / 2)))
    err = max(err, abs(w - w_of_b(b)))
print("   max error =", err)

print(SEP)
print("3. One-sided loss L(b) = int_{|t|<w} (1 - sinh r_d(t)) dt  vs bound 2w(1-e^{-b})")
print("   b        L_quad        L_closed      bound         L/b^1.5   p_b=L/2b  2sqrt(b)")
worst = 0
for b in [1e-6, 1e-4, 1e-2, 0.1, 0.5, 1, 2, 5, 10]:
    d = d_of_b(b)
    w = w_of_b(b)
    Lq = quad(lambda t: 1 - math.sinh(math.atanh(math.tanh(d / 2) * math.cosh(t))), -w, w,
              epsabs=1e-14, epsrel=1e-12)[0]
    bound = 2 * w * (1 - math.exp(-b))
    worst = max(worst, Lq / bound)
    print("   %-8g %.6e  %.6e  %.6e  %.4f    %.4f    %s" % (
        b, Lq, L_closed(b), bound, Lq / b ** 1.5, Lq / (2 * b), "%.4f" % (2 * math.sqrt(b)) if b <= 1 else "(<=2)"))
print("   max L/bound = %.4f (<1 OK).  Small-b asymptotics L ~ (4/3) b^{3/2}." % worst)
bs = np.concatenate([np.logspace(-8, 0, 400), np.linspace(1, 60, 400)])
pb = np.array([L_closed(b) / (2 * b) for b in bs])
ok1 = all(pb[bs <= 1] <= 2 * np.sqrt(bs[bs <= 1]))
ok2 = all(pb[bs >= 1] <= 2)
print("   p_b <= 2 sqrt(b) on (0,1]:", ok1, "  p_b <= 2 on [1,60]:", ok2,
      "  sup p_b/sqrt(b) on (0,1] = %.4f, sup p_b on [1,60] = %.4f" % (
          max(pb[bs <= 1] / np.sqrt(bs[bs <= 1])), max(pb[bs >= 1])))

print(SEP)
print("4. Four-point distances dist(A(u),B(u)) = 2 arsinh(k cosh u),  k = sinh(d/2)")
err = 0
for d in [0.3, 1.0, 1.7]:
    for u in [0.0, 0.5, 2.0, 6.0]:
        A = np.array([math.cosh(u), math.sinh(u), 0.0])
        err = max(err, abs(hdist(A, Bpt(u, d)) - 2 * math.asinh(math.sinh(d / 2) * math.cosh(u))))
print("   max error =", err)


def Delta4(u, b):  # 4[u - arsinh(k cosh u)] in high precision
    u, b = mp.mpf(u), mp.mpf(b)
    return 4 * (u - mp.asinh(mp.e ** (-b) * mp.cosh(u)))


def u_b(b):
    return b + 0.5 * math.log(4 / min(b, 1))


print("   Delta(u) -> 4b check: b=0.3, u=40:", float(Delta4(40, 0.3)), " 4b =", 1.2)
print("   choice u_b = b + 1/2 log(4/min(b,1)):  min over b of Delta(u_b)/(2b)")
bs = np.logspace(-12, 2, 3000)
ratios = [Delta4(mp.mpf(b) + mp.log(4 / mp.mpf(min(b, 1))) / 2, b) / (2 * mp.mpf(b)) for b in bs]
i = int(np.argmin([float(r) for r in ratios]))
print("   min (ratio - 1) = %.3e at b = %.3g   (needs >= 0; ratio -> 1 as b -> 0, so u_b is tight)" % (float(ratios[i] - 1), bs[i]))
print("   ratio-1 at b=1e-30: %.3e" % float(Delta4(mp.mpf('1e-30') + mp.log(4 / mp.mpf('1e-30')) / 2, mp.mpf('1e-30')) / mp.mpf('2e-30') - 1))

print(SEP)
print("5. Calibration deficiency: Kantorovich LP on the four points (orientation signs)")


def lp_sup(Dm, coeff):
    # sup sum coeff_i f_i  s.t. f_i - f_j <= D_ij ; f_0 = 0
    n = len(coeff)
    A, ub = [], []
    for i in range(n):
        for j in range(n):
            if i != j:
                row = np.zeros(n); row[i] = 1; row[j] = -1
                A.append(row); ub.append(Dm[i][j])
    res = linprog(-np.array(coeff), A_ub=A, b_ub=ub, bounds=[(0, 0)] + [(None, None)] * (n - 1))
    return -res.fun


for d, u in [(1.0, 1.0), (0.4, 3.0), (1.5, 5.0)]:
    pts = [np.array([math.cosh(-u), math.sinh(-u), 0.0]), np.array([math.cosh(u), math.sinh(u), 0.0]),
           Bpt(-u, d), Bpt(u, d)]           # a1=A(-u), a2=A(u), b1=B(-u), b2=B(u)
    Dm = [[hdist(p, q) for q in pts] for p in pts]
    anti = lp_sup(Dm, [-1, 1, 1, -1])        # B traversed from B(u) to B(-u): anti-parallel
    para = lp_sup(Dm, [-1, 1, -1, 1])        # B traversed from B(-u) to B(u): parallel
    Dp = 2 * math.asinh(math.sinh(d / 2) * math.cosh(u))
    print("   d=%.1f u=%.1f  window length 4u=%.4f | antiparallel sup=%.4f (=min(4u,2D)=%.4f) -> deficiency>=%.4f"
          " | parallel sup=%.4f -> deficiency>=%.4f" % (d, u, 4 * u, anti, min(4 * u, 2 * Dp), 4 * u - anti, para, 4 * u - para))
print("   => the four-point bound needs the two strands anti-parallel; it is the best bound obtainable")
print("      from a 1-Lipschitz potential (LP optimum = min(4u, D+ + D-)).")

print(SEP)
print("6. Basmajian shadow of B on A: half-length = atanh(sech d) = log coth(d/2)")
err = 0
for d in [0.05, 0.5, 1.0, 1.7]:
    s = 30.0
    x = Bpt(s, d)
    t_proj = math.atanh(x[1] / x[0])
    err = max(err, abs(t_proj - math.log(1 / math.tanh(d / 2))))
print("   max error (s=30 endpoint proxy) =", err)
print("   s_b = b + 1/2 log(1+e^{-2b}) >= 1/2 log 2 = %.4f; at b=0: %.4f" % (0.5 * math.log(2), math.log(1 / math.tanh(r0))))


def s_b(b):
    return b + 0.5 * math.log1p(math.exp(-2 * b))


print(SEP)
print("7. Multiplicities")
# strong: windows [c-u_b, c+u_b], u_b = b + log 2, disjoint cores [c-s_b, c+s_b]; b >= 1
gap = max(u_b(b) - s_b(b) for b in np.linspace(1, 60, 2000))
core = 2 * s_b(1)
print("   strong: x lies within %.4f of every core containing-window; cores have length >= %.4f" % (gap, core))
print("   => at most %d strong windows contain x (claimed <= 3)" % (2 if core > 2 * gap else 99))
counts = []
for j in range(0, 80):
    lo, hi = 2.0 ** (-j - 1), 2.0 ** (-j)
    bb = np.linspace(lo, hi, 200)[1:]
    umax = max(u_b(b) for b in bb)
    smin = s_b(lo)
    n = math.floor(umax / smin) + 1
    counts.append(n)
print("   weak class j: rigorous count floor(u_max/s_min)+1 for j=0..9:", counts[:10])
print("   claimed 7+j:                                    ", [7 + j for j in range(10)])
print("   all counts <= 7+j for j<80:", all(c <= 7 + j for j, c in enumerate(counts)))
x = 2 ** -0.5
K_claim = 6 + sum(2 * (7 + j) * x ** j for j in range(4000))
print("   K = 6 + sum 2(7+j)2^{-j/2} = %.10f ;  42+20sqrt2 = %.10f" % (K_claim, 42 + 20 * math.sqrt(2)))
print("   1 + 2K = %.10f ; 85+40sqrt2 = %.10f ; (1+2K)/2 = %.4f (corollary uses 71)" % (
    1 + 2 * K_claim, 85 + 40 * math.sqrt(2), (1 + 2 * K_claim) / 2))
# refined constant with the true counts and true sup of p_b per class
bsS = np.linspace(1, 80, 4000)
pS = max(L_closed(b) / (2 * b) for b in bsS)
Kref = 2 * pS
for j, n in enumerate(counts):
    lo, hi = 2.0 ** (-j - 1), 2.0 ** (-j)
    pj = max(L_closed(b) / (2 * b) for b in np.linspace(lo, hi, 60)[1:])
    Kref += n * pj
print("   refined K with exact counts and exact sup p_b per class: %.4f -> 1+2K = %.3f" % (Kref, 1 + 2 * Kref))

print(SEP)
print("8. Same-label collisions: singleton calibration forces sinh(d/2) >= 1.")
print("   Test: pair of pants (x,y,z), orthogeodesic eta from cuff x to itself (pentagon formulas")
print("   cosh(y/2)=sinh(eta/2)sinh p, cosh(z/2)=sinh(eta/2)sinh(x/2-p)).  Claim: x <= y+z => eta >= 2 r0.")


def eta_xx(x, y, z):
    f = lambda S: math.asinh(math.cosh(y / 2) / S) + math.asinh(math.cosh(z / 2) / S) - x / 2
    S = brentq(f, 1e-12, 1e12)
    return 2 * math.asinh(S)


rng = np.random.default_rng(0)
mn, viol = 1e9, 0
for _ in range(20000):
    y, z = rng.uniform(0.01, 30, 2)
    x = rng.uniform(0.01, y + z)
    e = eta_xx(x, y, z)
    mn = min(mn, e)
    viol += e < 2 * r0 - 1e-12
print("   20000 random pants with x <= y+z: min eta = %.6f, 2r0 = %.6f, violations = %d" % (mn, 2 * r0, viol))
print("   boundary case x=y+z=40: eta = %.8f" % eta_xx(40, 20, 20))
mx = 0
for _ in range(2000):
    y, z = rng.uniform(0.5, 30, 2)
    x = rng.uniform(y + z, y + z + 10)
    mx = max(mx, -eta_xx(x, y, z))
print("   (and when x > y+z the arc can be shorter: min eta found = %.4f)" % (-mx))
