"""Referee checks for 'Time asymmetry enhances recoverable entanglement in wormholes'.
Run: python3 check_core.py
"""
import itertools, math, random
import mpmath as mp
import sympy as sp

mp.mp.dps = 30

# ---------- 1. mapping class M_p ----------
print("== M_p ==")
for p in [1, 3, 5, 7, 9, 11]:
    M = sp.Matrix([[p, p - 1], [p**2 + 1, p**2 + 1 - p]])
    print(p, "det", M.det(), "mod2", (M % 2).tolist(), "beta=M(1,0)", list(M * sp.Matrix([1, 0])))

# ---------- 2. integer identity and |s|+|Nr-ps| >= p+1 ----------
print("== identity / lattice bound ==")
r, s, p = sp.symbols('r s p', integer=True)
N = p**2 + 1
print("identity residual:", sp.expand(s**2 + (N*r - p*s)**2 - N*(r**2 + (s - p*r)**2)))
for pp in [1, 3, 5, 7]:
    NN = pp**2 + 1
    mn = min(abs(ss) + abs(NN*rr - pp*ss)
             for rr in range(-60, 61) for ss in range(-400, 401)
             if (rr, ss) != (0, 0) and math.gcd(rr, ss) == 1)
    print(f"p={pp}: min over primitive slopes of |s|+|Nr-ps| = {mn}  (claim >= {pp+1})")

# intersection number on S_{0,4}: i((r,s),(u,v)) = 2|rv-su| -- check on standard examples
# (1,0) and (0,1) meet twice; (1,0),(1,1) twice; (1,0),(1,2) four times: standard (Farey) facts.
w = mp.asinh(1/mp.sinh(mp.mpf(1)/2))
print("w =", w, " 8w =", 8*w)


def posroot(P, Q, lin=3):
    # unique positive root of t^3 - lin*... handled by bisection: f(t)=t^3-3t^2-P t-Q
    f = lambda t: t**3 - 3*t**2 - P*t - Q
    lo, hi = mp.mpf(0), mp.mpf(1)
    while f(hi) < 0: hi *= 2
    return mp.findroot(f, (lo, hi), solver='anderson') if False else bisect(f, lo, hi)

def bisect(f, lo, hi):
    for _ in range(200):
        mid = (lo+hi)/2
        if f(mid) < 0: lo = mid
        else: hi = mid
    return (lo+hi)/2

# ---------- 3. Palesi-type systole bound sigma(H) ----------
def sigma_gen(hs):
    a = [2*mp.cosh(mp.mpf(h)/2) for h in hs]
    P = sum(a[i]*a[j] for i in range(4) for j in range(i+1, 4))
    Q = sum(x**2 for x in a) + a[0]*a[1]*a[2]*a[3] - 4
    t = posroot(P, Q)
    return 2*mp.acosh(t/2), t

def sigma(H):
    return sigma_gen([H]*4)[0]

print("== sigma ==")
print("four-cusp check: factor", sp.factor(sp.Symbol("t")**3-3*sp.Symbol("t")**2-24*sp.Symbol("t")-28))
for H in [1, 2, 4, 10, 30, 100]:
    print(f"H={H}: sigma={mp.nstr(sigma(H),15)}  sigma-4H/3={mp.nstr(sigma(H)-4*mp.mpf(H)/3,6)}")
s4 = sigma(4)
print("8 - sigma(4) =", 8 - s4, " (paper 1.683155488264257)")
print("c/12*sigma(4) =", s4/12, " (paper 0.526403709311311)")
print("gap 2/3 - sigma/12 =", mp.mpf(2)/3 - s4/12, " (paper 0.140262957355354)")
print("ratio static/cov =", (s4/12)/(mp.mpf(2)/3), " (fig: 78.96%)")
print("eps threshold (2H-sigma)/42 =", (8 - s4)/42, " (paper 0.0400751306729585)")
print("I floor (8-sigma)/6 =", (8 - s4)/6, " (paper 0.280525914710709)")

# polynomial factorisation (32) and H_c (33)
a, x = sp.symbols('a x')
Pa = x**3 - 3*x**2 - 6*a**2*x - (a**4 + 4*a**2 - 4)
print("factorisation (32) residual:", sp.expand(Pa.subs(x, a**2 - 2) - (a**3 - 4*a**2 + 4)*(a**3 + 4*a**2 - 4)))
ac = mp.mpf(4)/3 + mp.mpf(8)/3*mp.cos(mp.acos(mp.mpf(5)/32)/3)
print("a_c =", ac, " cubic residual", ac**3 - 4*ac**2 + 4)
Hc = 2*mp.acosh(ac/2)
print("H_c =", Hc, " (paper 2.457283307908998)  sigma(Hc)-2Hc =", sigma(Hc) - 2*Hc)
print("H_c/6 =", Hc/6, " (paper 0.409547217984833)")
# is sigma(H) < 2H exactly for H > H_c? scan
bad = [H for H in mp.linspace(0.05, 40, 800) if (sigma(H) < 2*H) != (H > Hc)]
print("sigma<2H <=> H>H_c violations in scan:", len(bad))

# ---------- 4. delta_*(4) ----------
d4 = mp.findroot(lambda d: 8 - d - sigma(4 + d), 0.8)
print("delta_*(4) =", d4, " (paper 0.819635182323976)  /6 =", d4/6, " (paper 0.136605863720662)")
print("2/15 =", mp.mpf(2)/15)
for H in [20, 50, 100]:
    dH = mp.findroot(lambda d: 2*H - d - sigma(H + d), 2*H/7)
    print(f"delta_*({H})/H = {mp.nstr(dH/H,10)}  (2/7 = {mp.nstr(mp.mpf(2)/7,10)})")
print("sigma(4.8) =", sigma(4.8), "< 7.2 ?", sigma(4.8) < 7.2)

# robustness certificate (53)-(57)
u = sp.symbols('u')
aa = u**2 - 2; xx = u**3 - 3*u
Q = u**5 - 6*u**4 + 8*u**3 + 7*u**2 - 18*u + 7
print("(54) residual:", sp.expand(Pa.subs({a: aa, x: xx}) - (u + 2)**2*(u**2 + u - 1)*Q))
v = sp.symbols('v')
print("(57):", sp.expand(Q.subs(u, v + sp.Rational(18, 5))))
print("Taylor bound 2258/625 =", sp.Rational(2258, 625), " 2cosh(6/5)=", mp.mpf(2)*mp.cosh(mp.mpf(6)/5))

# ---------- 5. curvature witness ----------
k = mp.findroot(lambda k: (1 - k)*8 - sigma((1 + k)*4), 0.14)
print("k_ent(H=4) =", k, " (paper 0.138355595909316)")
print("1-sigma(4)/8 =", 1 - s4/8, " (paper 0.210394436033032)")
K = 4*w*10
print("(75) p=3:", (K - 1)/(K + 1), " (paper 0.965079631696311)")
print("Wolpert radius 1/2 log(1+delta/8) =", mp.log(1 + d4/8)/2, " (paper 0.0487694824675541)")
print("1/4 log w =", mp.log(w)/4, " 1/2 log w =", mp.log(w)/2)

# ---------- 6. 3+1 asymmetric phase ----------
def sigma31(H, h):
    A = 2*mp.cosh(mp.mpf(H)/2); B = 2*mp.cosh(mp.mpf(h)/2)
    lam = A*(A + B); q = 3*A**2 + B**2 + A**3*B - 4
    t = posroot(3*lam, q)
    return 2*mp.acosh(t/2)
print("sigma31 vs sigma_gen:", sigma31(4, 3), sigma_gen([4, 4, 4, 3])[0])
hinf = mp.log(2 + mp.sqrt(5))
print("h_inf =", hinf, " 3 log phi =", 3*mp.log((1 + mp.sqrt(5))/2),
      " fixed-point residual:", hinf - 2*mp.log(2*mp.cosh(hinf/6)))
for H in [4, 10, 40, 200]:
    hmax = mp.findroot(lambda h: H + h - sigma31(H, h), 1.5)
    print(f"largest static h at H={H}: {hmax}")
print("(4,3) leakage floor H+h-sigma31 =", 4 + 3 - sigma31(4, 3), " (paper 0.9101973203891)")
# symbolic check of (66)
Uu, Vv = sp.symbols('U V', positive=True)
A_ = Uu + 1/Uu; B_ = Vv + 1/Vv
lam = A_*(A_ + B_); q = 3*A_**2 + B_**2 + A_**3*B_ - 4
X_ = Uu*Vv + 1/(Uu*Vv)
F = sp.expand(Uu**3*Vv**3*(X_**3 - 3*X_**2 - 3*lam*X_ - q))
Av = Vv**2*(Vv**4 - 4*Vv**2 - 1)
claim = (Av*Uu**6 - 6*Vv**3*(Vv**2 + 1)*Uu**5 - 6*Vv**2*(Vv**2 + 1)*Uu**4 - 4*Vv*(Vv**4 + 4*Vv**2 + 1)*Uu**3
         - 6*Vv**2*(Vv**2 + 1)*Uu**2 - 6*Vv*(Vv**2 + 1)*Uu - (Vv**4 + 4*Vv**2 - 1))
print("(66) residual:", sp.simplify(F - sp.expand(claim)))
print("A(v)=0 at v=e^{h/2}: h =", 2*mp.log(mp.sqrt(2 + mp.sqrt(5))))

# ---------- 7. Farey-tree test of the systole bound and the sharpness claim ----------
def farey_systole(a4, x0, y0, depth=14):
    """a4: boundary traces; x0,y0 positive traces of (1,0),(0,1); returns min trace over Farey tree.
    Partition attached to parity class of slope: (1,0)->{12|34}, (0,1)->{14|23}, (1,1)->{13|24}."""
    a1, a2, a3, a4_ = a4
    lam = {(1, 0): a1*a2 + a3*a4_, (0, 1): a1*a4_ + a2*a3, (1, 1): a1*a3 + a2*a4_}
    S = sum(t*t for t in a4) + a1*a2*a3*a4_ - 4
    # solve z for slope (1,1): z^2 - (xy - lam11) z + (x^2+y^2+lam10 x + lam01 y + S) = 0
    bq = x0*y0 - lam[(1, 1)]; cq = x0**2 + y0**2 + lam[(1, 0)]*x0 + lam[(0, 1)]*y0 + S
    disc = bq*bq - 4*cq
    if disc < 0:
        return None
    z0 = (bq - math.sqrt(disc))/2
    if z0 <= 2:
        return None
    par = lambda sl: (sl[0] % 2, sl[1] % 2)
    best = min(x0, y0, z0)
    # triple of (slope, trace); flip any coordinate
    stack = [(((1, 0), x0), ((0, 1), y0), ((1, 1), z0), 0, None)]
    seen = set()
    while stack:
        A, B, C, d, last = stack.pop()
        if d >= depth:
            continue
        trip = [A, B, C]
        for i in range(3):
            if i == last:
                continue
            (s1, t1), (s2, t2) = [trip[j] for j in range(3) if j != i]
            si, ti = trip[i]
            lamk = lam[par(si)]
            tn = t1*t2 - lamk - ti
            sn = (s1[0] + s2[0], s1[1] + s2[1]) if (s1[0]+s2[0], s1[1]+s2[1]) != si and (-(s1[0]+s2[0]), -(s1[1]+s2[1])) != si else (s1[0]-s2[0], s1[1]-s2[1])
            if tn < 2 - 1e-9:
                return ('inconsistent', tn)
            best = min(best, tn)
            new = list(trip); new[i] = (sn, tn)
            if tn < 1e7:
                stack.append((new[0], new[1], new[2], d + 1, i))
    return best

random.seed(1)
viol = 0; tested = 0; worst = 0.0
for _ in range(3000):
    hs = [random.uniform(0.2, 8) for _ in range(4)]
    a4 = [2*math.cosh(h/2) for h in hs]
    x0 = random.uniform(2.01, 60); y0 = random.uniform(2.01, 60)
    res = farey_systole(a4, x0, y0, depth=10)
    if res is None or isinstance(res, tuple):
        continue
    tested += 1
    T = float(sigma_gen(hs)[1])
    worst = max(worst, res/T)
    if res > T*(1 + 1e-9):
        viol += 1
print(f"Farey-tree systole test: {tested} random structures, violations of trace bound: {viol}, max systole/T = {worst:.6f}")

# sharpness: symmetric triple x=y=z=x_* at equal cuffs
for H in [1, 4, 10]:
    sg, t = sigma_gen([H]*4)
    a4 = [float(2*mp.cosh(mp.mpf(H)/2))]*4
    res = farey_systole(a4, float(t), float(t), depth=12)
    print(f"H={H}: x_*={float(t):.6f}, Farey systole from symmetric triple = {res}")

# monotonicity of unequal-cuff bound
mono_bad = 0
for _ in range(500):
    hs = [random.uniform(0.1, 10) for _ in range(4)]
    i = random.randrange(4); hs2 = list(hs); hs2[i] += random.uniform(0.01, 2)
    if sigma_gen(hs2)[0] < sigma_gen(hs)[0]:
        mono_bad += 1
print("monotonicity violations:", mono_bad)

# ---------- 8. finite cover Euler characteristic, AME code ----------
print("cover: N=2 genus", 2 - 1, "; chi_cover = -4 -> 2-2g-4=-4 -> g=1")
import numpy as np
def ame_entropies(q, d=None):
    d = d or q
    xs = list(range(d))
    psi = np.zeros((d, q, q, q))
    for j in range(d):
        for y in range(q):
            psi[j, y, (xs[j] + y) % q, (xs[j] + 2*y) % q] += 1
    psi /= np.linalg.norm(psi)
    out = {}
    labels = 'RABC'
    for k in [1, 2]:
        for sub in itertools.combinations(range(4), k):
            rest = [i for i in range(4) if i not in sub]
            m = np.transpose(psi, list(sub) + rest).reshape(int(np.prod([psi.shape[i] for i in sub])), -1)
            ev = np.linalg.svd(m, compute_uv=False)**2
            ev = ev[ev > 1e-14]
            out[''.join(labels[i] for i in sub)] = float(-(ev*np.log(ev)).sum())
    return out
e = ame_entropies(5)
print("AME q=5 entropies / log5:", {k: round(v/math.log(5), 6) for k, v in e.items()})
e = ame_entropies(5, d=3)
print("AME q=5,d=3: S(R)/log3", round(e['R']/math.log(3), 6), " I(R:A)=", round(e['R'] + e['A'] - e['RA'], 10))
