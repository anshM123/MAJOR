"""Check 2: sympy integral == own Fraction expansion == finite sum of the notes, n<=12, s in {2/5,1/2}.
Also: gamma_{n,k} from brute-force: q on a single element of V_(k,k) (highest-weight-type vector) for n<=5, exact.
Check 3: exact sign scan at s=2/5, n<=60 (and to 150)."""
import sympy as sp
from fractions import Fraction
from math import factorial, comb
from core import gamma_int, gamma_sum

u = sp.symbols('u')
bad = 0
for s in [sp.Rational(2, 5), sp.Rational(1, 2)]:
    for n in range(0, 13):
        for k in range(0, n + 1):
            I = sp.integrate((u - s) ** (n - k) * u ** k * (1 - u) ** (k + 1), (u, 0, 1))
            g_sym = I * sp.factorial(n + k + 2) / (sp.factorial(n) * sp.factorial(k + 1))
            fs = Fraction(int(s.p), int(s.q))
            g1 = gamma_int(n, k, fs); g2 = gamma_sum(n, k, fs)
            if not (sp.Rational(g1.numerator, g1.denominator) == g_sym and g1 == g2):
                bad += 1; print('MISMATCH', s, n, k, g_sym, g1, g2)
print('check2: sympy integral vs Fraction expansion vs finite sum, n<=12, s in {2/5,1/2}: mismatches =', bad)

# closed forms at s=1/2 quoted in the notes
h = Fraction(1, 2); badc = 0
for n in range(1, 40):
    for l in range(0, n // 2 + 1):
        if n - 2 * l >= 0:
            cf = Fraction(factorial(2 * l) * factorial(n - l + 1), 4 ** l * factorial(l) * factorial(n) * (n - 2 * l + 1))
            badc += gamma_int(n, n - 2 * l, h) != cf
        if n - 2 * l - 1 >= 0:
            cf = -Fraction(factorial(2 * l + 1) * factorial(n - l), 2 * 4 ** l * factorial(l) * factorial(n) * (n - 2 * l))
            badc += gamma_int(n, n - 2 * l - 1, h) != cf
print('s=1/2 closed forms of the notes, n<40: mismatches =', badc)

print('\nTable gamma_{n,k}(2/5), n<=6:')
for n in range(0, 7):
    print(n, [str(gamma_int(n, k, Fraction(2, 5))) for k in range(n + 1)])

print('\ncheck3: exact scan s=2/5')
s = Fraction(2, 5)
neg, zero = [], []
gmin = {}
for n in range(0, 151):
    vals = [gamma_int(n, k, s) for k in range(n + 1)]
    for k, v in enumerate(vals):
        if v < 0: neg.append((n, k, str(v)))
        if v == 0: zero.append((n, k))
    gmin[n] = min(vals)
print('negative entries (n<=150):', neg)
print('zero entries (n<=150):', zero)
print('argmin k of gamma_{n,.} and g_n/0.6^n for a few n:')
for n in [4, 5, 6, 10, 20, 40, 60, 100, 150]:
    vals = [gamma_int(n, k, s) for k in range(n + 1)]
    kmin = min(range(n + 1), key=lambda k: vals[k])
    print(f'  n={n} kmin={kmin} g_n={float(vals[kmin]):.4e} g_n/0.6^n={float(vals[kmin]) / 0.6 ** n:.5f}')

# k=0 closed form and k=1 small-m values
ok = all(gamma_int(m, 0, s) == (1 - s) ** (m + 2) - (m + 2) * (1 - s) * s ** (m + 1) - (m + 1) * s ** (m + 2)
         for m in range(0, 80))
print('k=0 closed form (1-s)^{m+2}-(m+2)(1-s)s^{m+1}-(m+1)s^{m+2} == gamma_{m,0}, m<80:', ok)
print('k=1, odd m<=15, gamma_{m+1,1}(2/5):', [str(gamma_int(m + 1, 1, s)) for m in range(1, 16, 2)])

# k=1 tail bound ratio used for m>=17
import math
r = [0.009 * 0.05 * 0.45 ** m / ((4 / 27) * 0.4 ** (m + 1) / (m + 1)) for m in range(17, 40, 2)]
print('k=1 tail bound ratio m=17,19,..:', [round(x, 4) for x in r])
# check w1>=0.009 on [0.85,0.9] and max w1 = 4/27
import numpy as np
uu = np.linspace(0.85, 0.9, 100001); print('min w1 on [0.85,0.9]=', (uu * (1 - uu) ** 2).min())
uu = np.linspace(0, 1, 1000001); print('max w1 on [0,1]=', (uu * (1 - uu) ** 2).max(), 4 / 27)

# reflection lemma: brute check w_k(s+x) >= w_k(s-x) on grid, k>=2, s=2/5; and failure at k=1
for k in [1, 2, 3, 10]:
    xs = [Fraction(i, 1000) * s for i in range(0, 1000)]
    w = lambda t: t ** k * (1 - t) ** (k + 1)
    viol = [x for x in xs if w(s + x) < w(s - x)]
    print(f'reflection k={k}: violations on grid of [0,s): {len(viol)}')

# reflection threshold at other s (sanity of the lemma statement): for each s in a list, all negative entries have k < s/(1-2s)
for s2 in [Fraction(1, 3), Fraction(2, 5), Fraction(3, 7), Fraction(9, 20)]:
    thr = s2 / (1 - 2 * s2)
    negs = [(n, k) for n in range(0, 61) for k in range(n + 1) if gamma_int(n, k, s2) < 0]
    print(f's={s2} thr={float(thr):.3f} negatives n<=60: {negs}; all k<thr: {all(k < thr for _, k in negs)}')
