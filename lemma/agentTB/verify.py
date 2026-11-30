"""Exact checks of the block-certificate identities (functions of the click count k, after symmetrisation).
sym(W_1/2^{(x)m} (x) Q^{(x)(n-m)})(k) = C(m,k)(-1/2)^k / C(n,k)."""
from fractions import Fraction as Fr
from math import comb
def f(n, m): return [Fr(comb(m, k), comb(n, k))*Fr(-1, 2)**k for k in range(n+1)]
def g(n, sig, M=2): return [(-sig)**k if k <= M else Fr(0) for k in range(n+1)]
ok = True
for n in range(2, 40):                      # TB_2 at sigma = 1/n from EP_2
    d = [a-b for a, b in zip(g(n, Fr(1, n)), f(n, 2))]; ok &= min(d) >= 0
print("T_n(1/n) - avg W W Q >= 0 pointwise, n=2..39:", ok, "; n=5,sig=1/5 remainder:", [a-b for a, b in zip(g(5, Fr(1, 5)), f(5, 2))])
ok = True
for n in range(3, 40):                      # TB_2 at sigma = 3/(2n) from EP_3
    d = [a-b for a, b in zip(g(n, Fr(3, 2*n)), f(n, 3))]; ok &= min(d) >= 0
print("T_n(3/2n) - avg W W W Q >= 0 pointwise, n=3..39:", ok, "; n=7,sig=1/5:", min(a-b for a, b in zip(g(7, Fr(1, 5)), f(7, 3))) >= 0)
for m in (2, 3, 4, 5):                      # FO1 bound a = 2n/(2n+m) from EP_m
    ok = True
    for n in range(m, 40):
        a = Fr(2*n, 2*n+m); tgt = [a-1 if k == 1 else a for k in range(n+1)]
        ok &= min(t-a*x for t, x in zip(tgt, f(n, m))) >= 0
    print("P1 <= 2n/(2n+m) certified by sym(W^m Q^(n-m)), m=%d, n=m..39:" % m, ok)
