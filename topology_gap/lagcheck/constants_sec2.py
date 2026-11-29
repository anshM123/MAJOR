"""Constants for Section 2: rigorous versions of claims (i), (ii), the case-C weight and the global sum."""
import math
import numpy as np

r0 = math.asinh(1.0)
bs = np.concatenate([np.logspace(-10, -1, 400), np.linspace(0.1, 1.0, 400)])


def geom(b):
    d = 2 * math.asinh(math.exp(-b))
    V = math.acosh(2 * math.sqrt(2) / math.sinh(d))
    eps2 = 1 - math.cosh(d) ** 2 / math.cosh(2 * r0) ** 2
    eps = math.sqrt(max(eps2, 0))
    E = 2 * r0 * math.atanh(eps) + eps * (2 * r0 - d)     # int r r''/(1-r'^2) <= 2r0 artanh r'(t+)
    return d, V, eps, E


print("== (i') identity |I_A| = 2V + lamA(t+) + lamA(t-),  V = arccosh(2 sqrt2 / sinh d)")
cV = max(2 * geom(b)[1] / math.sqrt(b) for b in bs)
print("   sup_{0<b<1} 2V/sqrt(b) = %.4f   (claim uses 14)" % cV)
print("   b->0: 2V/sqrt(b) -> 2 sqrt(3) = %.4f" % (2 * math.sqrt(3)))

print("== (i) literal: t+ - s+ <= min(E_b, d + 2 r0)  =>  |I_A| <= c(b) + lamB(s+) + lamB(s-),")
print("   c(b) = 2V + 2 min(E_b, d + 2r0)")
worst = max((2 * geom(b)[1] + 2 * min(geom(b)[3], geom(b)[0] + 2 * r0)) / math.sqrt(b) for b in bs)
arg = max(bs, key=lambda b: (2 * geom(b)[1] + 2 * min(geom(b)[3], geom(b)[0] + 2 * r0)) / math.sqrt(b))
print("   sup c(b)/sqrt(b) = %.4f at b = %.4f   (<= 14 ?) %s" % (worst, arg, worst <= 14))
for b in [1e-6, 1e-3, 0.05, 0.2, 0.5, 1.0]:
    d, V, eps, E = geom(b)
    print("   b=%-7g eps_b/sqrt(b)=%.3f  E_b/sqrt(b)=%.3f  (d+2r0)/sqrt(b)=%.3f  c(b)/sqrt(b)=%.3f" % (
        b, eps / math.sqrt(b), E / math.sqrt(b), (d + 2 * r0) / math.sqrt(b),
        (2 * V + 2 * min(E, d + 2 * r0)) / math.sqrt(b)))

print("== (ii): with u = b + 1/2 log(4/b) + c0, the proof needs w=u-lam+ >= b + 1/2log(4/b) + (c0-8r0) and")
print("   (a) w - b >= d,  (b) 2 e^{-2w}(1+e^{2b}) <= b.  Smallest c0 that works for all b in (0,1):")
def ok(c0):
    for b in bs:
        d = 2 * math.asinh(math.exp(-b))
        w = b + 0.5 * math.log(4 / b) + c0 - 8 * r0
        if w - b < d or 2 * math.exp(-2 * w) * (1 + math.exp(2 * b)) > b:
            return False
    return True
lo, hi = 8 * r0, 12.0
for _ in range(50):
    mid = (lo + hi) / 2
    hi, lo = (mid, lo) if ok(mid) else (hi, mid)
print("   c0_min = %.4f  (claim uses 12: %s)" % (hi, ok(12.0)))

print("== case-C weight: L_A <= (1-e^{-b})(2V + lam+ + lam-) <= max(V,b)/... -> L_A <= c_w sqrt(b) Delta")
cw = max(max(geom(b)[1], b) * (1 - math.exp(-b)) / b / math.sqrt(b) for b in bs)
print("   c_w = sup max(V,b)(1-e^-b)/b^{3/2} = %.4f  (claim uses 8)" % cw)

print("== global weighted multiplicity, Section 2")
def s_b(b): return b + 0.5 * math.log1p(math.exp(-2 * b))
def ucase(b): return b + 0.5 * math.log(4 / b) + 12
n = []
for j in range(200):
    lo_, hi_ = 2.0 ** (-j - 1), 2.0 ** (-j)
    bb = np.linspace(lo_, hi_, 300)[1:]
    umax = max(ucase(b) for b in bb)
    n.append(math.floor(umax / s_b(lo_)) + 1)
print("   weak counts n_j (j=0..9):", n[:10], " claimed 42+j:", [42 + j for j in range(10)])
print("   n_j <= 42+j for all j<200:", all(n[j] <= 42 + j for j in range(200)))
x = 2 ** -0.5
long_A = math.ceil(4 * r0 / math.log(2)) + 1
print("   long A-side windows containing a point (I_A in shadow +- 2r0, shadows >= log2): <=", long_A)
claimed = 56 + 16 * sum((42 + j) * x ** j for j in range(3000))
mine = (2 * long_A + 2 * 1 + 4 * 2 * 2) + 16 * sum(n[j] * x ** j if j < 200 else 0 for j in range(200))
mine_sharp = (2 * long_A + 2 * 1 + 4 * 2 * 2) + 2 * sum(n[j] * cw * x ** j for j in range(200))
print("   claimed total 56 + 16 sum(42+j)2^{-j/2} = %.2f (< 2500: %s)" % (claimed, claimed < 2500))
print("   rigorous recount with the claimed weights (2, 4, 8 sqrt b) = %.2f" % mine)
print("   rigorous recount with weight c_w sqrt(b) in case C        = %.2f" % mine_sharp)
