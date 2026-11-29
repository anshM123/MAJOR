"""Referee check: elementary inequalities used in the vacuum budget proof (Lemmas S5, S6, Thm S1)
and in Lemma S15 (b < 1), by dense sampling.
  (i)  Lemma S5: 4[u_b - arcsinh(e^{-b} cosh u_b)] >= 2b, u_b = b + 0.5 log(4/min(b,1)).
  (ii) Lemma S6: shadow half-length log coth(d/2) >= 0.5 log 2 for d < 2 r0; = b + 0.5 log(1+e^{-2b}).
  (iii) Thm S1: w(b) <= u_b (collision loss window inside the charged window).
  (iv) Lemma S15: phi(w) < w - b for w > b + 0.5 log(4/b) + 12 - 8 r0, 0<b<1.
"""
import mpmath as mp
mp.mp.dps = 30
r0 = mp.asinh(1)
ub = lambda b: b + mp.log(4/min(b, 1))/2
w = lambda b: mp.asinh(mp.sqrt((mp.e**(2*b) - 1)/2))
bs = [mp.mpf(10)**(-k) for k in range(1, 12)] + [mp.mpf(i)/50 for i in range(1, 500)]
m1 = min(4*(ub(b) - mp.asinh(mp.e**(-b)*mp.cosh(ub(b)))) - 2*b for b in bs)
print("(i)  min over b of Delta(u_b) - 2b  =", m1)
d = lambda b: 2*mp.asinh(mp.e**(-b))
m2 = max(abs(mp.log(mp.coth(d(b)/2)) - (b + mp.log(1 + mp.e**(-2*b))/2)) for b in bs)
print("(ii) shadow formula max error      =", m2, "; at d->2r0:", mp.log(mp.coth(r0)), "vs", mp.log(2)/2)
print("(iii) min u_b - w(b)                =", min(ub(b) - w(b) for b in bs))
def phi(v, b):
    k = mp.e**(-b)
    return 2*mp.asinh(k*mp.cosh(v)) - v
worst = mp.inf
for b in [mp.mpf(10)**(-k) for k in range(1, 10)] + [mp.mpf(i)/20 for i in range(1, 20)]:
    w0 = b + mp.log(4/b)/2 + 12 - 8*r0
    for extra in [0, 0.01, 0.1, 1, 5, 20]:
        ww = w0 + extra
        worst = min(worst, (ww - b) - phi(ww, b))
print("(iv) min (w-b) - phi(w)            =", worst)
