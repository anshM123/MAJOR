"""Independent re-verification of every number reported in GENUS_SHARP.md.
Run:  python3 verify_all.py      (about 2-4 minutes)

Sections
 A. exact identities: H_c from the paper's cubic and from the new capacity identity
 B. the cut-locus capacity bound: thresholds, slope, lemma checks
 C. geometry engine checks (genus 0 Palesi values, H_c, 2H_c, 3H_c, Basmajian)
 D. the genus-1 optimum: high precision active set, complete enumeration with two
    independent enumerators (Python and C), fixed-H certificates
 E. equality cases of the capacity bound in genus 1 (regular hexagon surfaces)
 F. genus-2 best surface (if g2_opt.json exists)
 G. consequences: covers, genus table
"""
import json, math, os, sys, time, random
import numpy as np
import mpmath as mp
import sympy as sp
from hexsurf import *
from mpsurf import MPSurface

here = os.path.dirname(os.path.abspath(__file__))
os.chdir(here)
ok = True
def check(name, cond):
    global ok
    print(("  [ok]   " if cond else "  [FAIL] ") + name)
    ok = ok and bool(cond)

mp.mp.dps = 40
print("== A. exact identities")
Hc_paper = 2 * mp.acosh((mp.mpf(4) / 3 + mp.mpf(8) / 3 * mp.cos(mp.acos(mp.mpf(5) / 32) / 3)) / 2)
Hc_new = mp.findroot(lambda H: 6 * mp.asinh(mp.tanh(H / 2) / 2) - H, 2.4)
print("   H_c (paper eq. 32)            =", mp.nstr(Hc_paper, 30))
print("   root of H = 6 arsinh(tanh(H/2)/2) =", mp.nstr(Hc_new, 30))
check("the two definitions of H_c agree to 30 digits", abs(Hc_paper - Hc_new) < mp.mpf(10) ** -30)
c = sp.symbols('c')
ch = 4 * c ** 3 - 3 * c                       # cosh(H/2) in terms of c = cosh(H/6)
new_id = sp.expand(4 * (c ** 2 - 1) * ch ** 2 - (ch ** 2 - 1))   # 4 sinh^2(H/6) cosh^2(H/2) = sinh^2(H/2)
cubic = sp.expand((2 * ch) ** 3 - 4 * (2 * ch) ** 2 + 4)
g = sp.gcd(sp.Poly(new_id, c), sp.Poly(cubic, c))
print("   common factor in c = cosh(H/6):", g.as_expr())
cstar = mp.cosh(Hc_new / 6)
check("8c^3-4c^2-6c+1 vanishes at c = cosh(H_c/6)", abs(8 * cstar ** 3 - 4 * cstar ** 2 - 6 * cstar + 1) < mp.mpf(10) ** -35)

print("== B. capacity bound  H <= 6(g+1) arsinh(tanh(H/2)/2)")
caps = {}
for gg in range(0, 6):
    r = mp.findroot(lambda H: 6 * (gg + 1) * mp.asinh(mp.tanh(H / 2) / 2) - H, 3 * (gg + 1))
    rold = mp.findroot(lambda H: H * mp.coth(H / 2) - mp.pi * (gg + 1), 3 * (gg + 1))
    caps[gg] = r
    print("   g=%d  new H_max = %s   old (Thm 11) = %s" % (gg, mp.nstr(r, 15), mp.nstr(rold, 15)))
slope = 1 / (6 * mp.log((1 + mp.sqrt(5)) / 2))
check("slope 1/(6 arsinh 1/2) = 1/(6 ln golden ratio) = %s" % mp.nstr(slope, 15), abs(slope - 1 / (6 * mp.asinh(0.5))) < 1e-30)
# lemma: integral identity and minimal stretch area
from scipy.integrate import quad
q, x = 0.8814, 0.4812
I = quad(lambda u: math.sinh(math.atanh(math.tanh(q) * math.cosh(u))), 0, x, epsabs=1e-14)[0]
check("Fermi-area identity int_0^x sinh(artanh(tanh q cosh u)) = arcsin(sinh x sinh q)", abs(I - math.asin(math.sinh(x) * math.sinh(q))) < 1e-12)
# random-surface test of the geometric inequality  l(dC) <= 12|chi| arsinh(1/(2 sinh r))
random.seed(11)
worst = 0
for N in (1, 2):
    tri = tet_cover(N, find_cocycle(N) if N > 1 else (0,) * 6)
    for trial in range(25):
        a = [math.exp(random.uniform(-0.8, 1.3)) for _ in range(tri['nE'])]
        S = Surface(tri, a)
        og = shortest_orthogeodesics(S, min(a) + 0.5)
        r = min(og + list(a)) / 2
        worst = max(worst, S.h.sum() / (12 * 2 * N * math.asinh(1 / (2 * math.sinh(r)))))
check("l(dC) <= 12|chi| arsinh(1/(2 sinh r)) on 50 random surfaces (max ratio %.4f)" % worst, worst <= 1 + 1e-12)

print("== C. geometry engine")
tri0 = tet_cover(1, (0,) * 6)
def sigma(H):
    A = 2 * mp.cosh(mp.mpf(H) / 2)
    f = lambda y: y ** 3 - 3 * y ** 2 - 6 * A ** 2 * y - (A ** 4 + 4 * A ** 2 - 4)
    return 2 * mp.acosh(mp.findroot(f, 3 * A ** 2) / 2)
for a in (0.7, 1.3):
    S = Surface(tri0, [a] * 6)
    m, E = margin_fast(S, L=2 * S.h[0] + 0.5)
    check("tetrahedral a=%.1f: pair systole %.10f = Palesi sigma(h) %.10f" % (a, E[4], float(sigma(S.h[0]))), abs(E[4] - float(sigma(S.h[0]))) < 1e-9)
from scipy.optimize import brentq
for N, target in ((1, 1), (2, 2), (3, 3)):
    tri = tet_cover(N, find_cocycle(N) if N > 1 else (0,) * 6)
    f = lambda a: margin_fast(Surface(tri, [a] * tri['nE']), L=2 * Surface(tri, [a] * tri['nE']).h.mean() + 0.5)[0]
    a0 = brentq(f, 1.2, 4, xtol=1e-14)
    Hn = Surface(tri, [a0] * tri['nE']).h.mean()
    check("regular N=%d cover threshold %.12f = %d H_c" % (N, Hn, target), abs(Hn - target * float(Hc_new)) < 1e-9)
d = json.load(open('g1_opt.json'))
a1 = [float(v) for v in d['arcs']]
tri1 = tet_cover(2, find_cocycle(2))
S1 = Surface(tri1, a1)
tot, cnt = basmajian_partial(S1, 8)
check("Basmajian identity at the genus-1 optimum: partial sum %.6f vs l(dC)/2 = %.6f (tail < 0.07)" % (tot, S1.h.sum() / 2), 0 < S1.h.sum() / 2 - tot < 0.07)

print("== D. genus-1 optimum")
H1 = mp.mpf(d['H'])
print("   H_1* =", mp.nstr(H1, 25))
M = MPSurface(tri1, [mp.mpf(v) for v in d['arcs']])
check("four boundary lengths equal to 25 digits", max(abs(hh - H1) for hh in M.h) < mp.mpf(10) ** -25)
d0 = 2 * mp.asinh(mp.coth(H1 / 2))
nd0 = sum(1 for v in d['arcs'] if abs(mp.mpf(v) - d0) < mp.mpf(10) ** -20)
check("%d of 12 arcs equal d0(H_1*) = 2 arsinh(coth(H/2)) = %s" % (nd0, mp.nstr(d0, 15)), nd0 == 6)
# complete enumeration with the (independent) pure-Python enumerator
t = time.time()
mpy, Epy, geos = margin(S1, L=2 * S1.h.mean() + 0.3)
mc, Ec = margin_fast(S1, L=2 * S1.h.mean() + 0.3)
print("   E internal (python):", np.round(Epy, 10), " (%.1fs)" % (time.time() - t))
print("   E internal (C)     :", np.round(Ec, 10))
check("python and C enumerators agree", max(abs(x - y) for x, y in zip(Epy, Ec)) < 1e-9)
check("margin at the optimum is zero up to rounding (%.1e)" % mpy, abs(mpy) < 1e-9)
# high precision lengths of the active cuts
curves = distinct_curves(S1, enumerate_fast(S1, 2 * S1.h.mean() + 0.01))
b = S1.bclass
worst_hp = mp.mpf(10)
for cv in curves:
    pass
# single separating curves of the three pair classes, shortest:
for (i, j) in [(0, 1), (0, 2), (0, 3)]:
    t_ = b[i] ^ b[j]
    singles = [cv for cv in curves if cv['cls'] == t_]
    best = min(singles, key=lambda cv: cv['len'])
    L_hp = M.word_length(best['states'])
    check("shortest separating curve for pair %d%d has length 2H_1* to 25 digits" % (i + 1, j + 1), abs(L_hp - 2 * H1) < mp.mpf(10) ** -25)
# consistency with the collision lemma used in Theorem B: shortest orthogeodesic >= d0(H)
og = shortest_orthogeodesics(S1, 4.0)
smin = min(og + a1)
check("shortest orthogeodesic %.12f >= d0(H_1*) %.12f (attained: collision lemma is tight here)" % (smin, float(d0)), smin > float(d0) - 1e-9)
# fixed-H certificates
if os.path.exists('g1_fixedH.json'):
    for rec in json.load(open('g1_fixedH.json')):
        if rec['H'] in (5.03, 5.0):
            S = Surface(tri1, rec['arcs'])
            m_c, E_c = margin_fast(S, L=2 * S.h.mean() + 0.5)
            m_p, E_p, _ = margin(S, L=2 * S.h.mean() + 0.5)
            check("H=%.2f surface: boundaries %.12f, margin C %.6f / python %.6f > 0" % (rec['H'], S.h.mean(), m_c, m_p),
                  m_c > 1e-3 and m_p > 1e-3 and np.ptp(S.h) < 1e-9 and abs(S.h.mean() - rec['H']) < 1e-9)

print("== E. equality cases of the capacity bound in genus 1")
from triangulations import all_types, degrees, to_tri
types = [nb for nb in all_types([list(r) for r in tri1['nbr']]) if degrees(nb) == [6, 6, 6, 6]]
Hcap1 = float(caps[1])
for nb in types:
    tri = to_tri(nb)
    a = 2 * math.asinh(1 / math.tanh(Hcap1 / 2))
    S = Surface(tri, [a] * tri['nE'])
    m, E = margin_fast(S, L=2 * S.h.mean() + 0.5)
    check("regular type at the bound (H=%.8f): margin %.4f < 0, so not a realisation" % (S.h.mean(), m), m < -0.5 and abs(S.h.mean() - Hcap1) < 1e-9)

print("== F. genus 2")
if os.path.exists('g2_opt.json'):
    d2 = json.load(open('g2_opt.json'))
    tri2 = tet_cover(3, find_cocycle(3))
    S2 = Surface(tri2, [float(v) for v in d2['arcs']])
    m2c, E2c = margin_fast(S2, L=2 * S2.h.mean() + 0.3)
    print("   H_2* candidate =", d2['H'], " C-margin %.2e" % m2c, " E", np.round(E2c, 8))
    check("genus-2 surface realises E_H (margin >= -1e-9, boundaries equal)", m2c > -1e-9 and np.ptp(S2.h) < 1e-9)
    if 'cert' in d2:
        S3 = Surface(tri2, d2['cert']['arcs'])
        m3, E3 = margin_fast(S3, L=2 * S3.h.mean() + 0.5)
        check("genus-2 certificate at H=%.4f has margin %.5f > 0" % (S3.h.mean(), m3), m3 > 1e-3 and np.ptp(S3.h) < 1e-9)
else:
    print("   (no g2_opt.json)")

print("== G. consequences")
H1f = float(H1)
def lower(H): return max(0, math.ceil(H / (6 * math.asinh(math.tanh(H / 2) / 2)) - 1e-12) - 1)
def lower_old(H): return math.floor(H / math.tanh(H / 2) / math.pi)
def upper(H): return min(math.ceil(H / float(Hc_new)) - 1, 2 * math.ceil(H / H1f) - 1)
for H in (4, 6, 10, 20, 50, 100):
    print("   H=%5.1f  old [%d,%d]  new [%d,%d]" % (H, lower_old(H), math.ceil(H / float(Hc_new)) - 1, lower(H), upper(H)))
print("   slope bounds: %.6f <= liminf g/H,  limsup g/H <= 2/H_1* = %.6f   (old: %.6f, %.6f)" % (float(slope), 2 / H1f, 1 / math.pi, 1 / float(Hc_new)))
print()
print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
