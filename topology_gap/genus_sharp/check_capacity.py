"""Independent checks of the cut-locus capacity bound
    l(dC) <= 12 |chi(C)| arsinh( 1 / (2 sinh r) ),   r = half the shortest orthogeodesic,
and of its consequence for E_H:  H <= 6 (g+1) arsinh( tanh(H/2)/2 )."""
import math, random
import numpy as np
import mpmath as mp
from scipy.integrate import quad
from hexsurf import *

mp.mp.dps = 30
print("== 1. Fermi profile of a geodesic: tanh t = tanh r cosh(s-c) ==")
# hyperboloid model: L = {(cosh s, sinh s, 0)}; point at Fermi (s,t): (cosh t cosh s, cosh t sinh s, sinh t)
def fermi(s, t):
    return np.array([math.cosh(t)*math.cosh(s), math.cosh(t)*math.sinh(s), math.sinh(t)])
def mink(x, y): return x[0]*y[0]-x[1]*y[1]-x[2]*y[2]
r, c = 0.7, 0.3
# geodesic M through Fermi point (c, r) perpendicular to the normal: spacelike normal vector n_M
P = fermi(c, r)
# tangent of M at P is d/ds of the equidistant direction rotated: M is orthogonal to the normal geodesic at P
# normal geodesic direction at P: d/dt fermi(c,t)
Tn = np.array([math.sinh(r)*math.cosh(c), math.sinh(r)*math.sinh(c), math.cosh(r)])
# M = {x : <x, Tn> = 0} (plane through origin containing P, orthogonal to Tn)
errs = []
for s in np.linspace(-0.7, 1.2, 11):
    tt = math.atanh(math.tanh(r)*math.cosh(s-c))
    errs.append(abs(mink(fermi(s, tt), Tn)))
print("   max |<point, normal>| on predicted profile:", max(errs))

print("== 2. integral identity  int_0^x sinh(artanh(tanh q cosh u)) du = arcsin(sinh x sinh q) ==")
for q, x in [(0.88, 0.48), (1.0, 0.3), (0.5, 1.2)]:
    if math.sinh(x)*math.sinh(q) < 1:
        I = quad(lambda u: math.sinh(math.atanh(math.tanh(q)*math.cosh(u))), 0, x)[0]
        print("   q=%.2f x=%.2f  integral=%.15f  closed=%.15f" % (q, x, I, math.asin(math.sinh(x)*math.sinh(q))))

print("== 3. minimal area over a stretch of length lam among geodesic profiles with rho>=rM ==")
rM = math.asinh(1.0)
def area(lam, rr, cc):
    f = lambda s: math.tanh(rr)*math.cosh(s-cc)
    if max(f(0), f(lam)) >= 1: return math.inf
    if 0 <= cc <= lam and rr < rM - 1e-12: return math.inf
    if not (0 <= cc <= lam) and min(f(0), f(lam)) < math.tanh(rM) - 1e-12: return math.inf
    return quad(lambda s: math.sinh(math.atanh(f(s))), 0, lam)[0]
random.seed(3)
for lam in [0.5, 0.96, 1.5]:
    G = 2*math.asin(math.sinh(lam/2)*math.sinh(rM))
    best = math.inf
    for _ in range(4000):
        cc = random.uniform(-3, lam+3)
        if 0 <= cc <= lam:
            rr = rM + random.expovariate(5)
        else:
            u0 = min(abs(cc), abs(cc-lam))
            rmin = math.atanh(math.tanh(rM)/math.cosh(u0))
            rr = rmin + random.expovariate(5)
        best = min(best, area(lam, rr, cc))
    print("   lam=%.2f  G(lam)=%.10f  random-search min=%.10f" % (lam, G, best))

print("== 4. thresholds from  H = 6(g+1) arsinh(tanh(H/2)/2) ==")
Hc = mp.mpf('2.457283307908998')
for g in range(0, 6):
    r = mp.findroot(lambda H: 6*(g+1)*mp.asinh(mp.tanh(H/2)/2) - H, 3*(g+1))
    print("   g=%d  H_max <= %s" % (g, mp.nstr(r, 16)))
print("   genus-0 value equals H_c:", mp.nstr(6*mp.asinh(mp.tanh(Hc/2)/2) - Hc, 5))
print("   slope 1/(6 arsinh(1/2)) =", mp.nstr(1/(6*mp.asinh(mp.mpf(1)/2)), 16))

print("== 5. geometric lemma on random surfaces (g=0,1): l(dC) <= 12|chi| arsinh(1/(2 sinh r)) ==")
random.seed(7)
for N in (1, 2):
    tri = tet_cover(N, find_cocycle(N) if N > 1 else (0,)*6)
    chi = -2*N
    worst = -1
    for trial in range(40):
        if trial < 3:
            a = [0.8 + 0.6*trial]*tri['nE']
        else:
            a = [math.exp(random.uniform(-1.0, 1.3)) for _ in range(tri['nE'])]
        S = Surface(tri, a)
        og = shortest_orthogeodesics(S, min(a) + 0.5)
        d = min(og + list(a))
        r = d/2
        bound = 12*abs(chi)*math.asinh(1/(2*math.sinh(r)))
        ratio = S.h.sum()/bound
        worst = max(worst, ratio)
        if trial < 3:
            print("   N=%d regular a=%.2f: T=%.12f bound=%.12f shortest ortho=%.6f (min arc %.6f)" % (N, a[0], S.h.sum(), bound, d, min(a)))
    print("   N=%d: max T/bound over 40 surfaces = %.6f" % (N, worst))
