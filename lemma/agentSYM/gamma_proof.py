"""Checks for the proof that gamma_{n,k}(2/5) >= 0 for all n not in {1,3} (SYM.md Sec. 2), and for the
closed form of the rank-2 minimiser family span{|0^n>, W_n} (SYM.md Sec. 3)."""
import sympy as sy
from fractions import Fraction as Fr
from math import comb
from sym_core import gamma, basis, mult, q_exact_real_imag, norm2_exact
import numpy as np

u, t = sy.symbols('u t')
# (1) integral representation  gamma_{n,k}(t) = int_0^1 (u-t)^{n-k} u^k (1-u)^{k+1} du / B(n+1,k+2)
bad = 0
for n in range(1, 9):
    for k in range(n + 1):
        I = sy.integrate((u - t) ** (n - k) * u ** k * (1 - u) ** (k + 1), (u, 0, 1))
        Bn = sy.Rational(sy.factorial(n) * sy.factorial(k + 1), sy.factorial(n + k + 2))
        for tv in (sy.Rational(2, 5), sy.Rational(1, 2), sy.Rational(1, 3)):
            lhs = sy.nsimplify(I.subs(t, tv) / Bn)
            rhs = gamma(n, k, Fr(int(tv.p), int(tv.q)))
            if sy.Rational(rhs.numerator, rhs.denominator) != lhs:
                bad += 1
print(f"(1) integral representation vs finite sum, n<=8, all k, t in {{2/5,1/2,1/3}}: mismatches = {bad}")

# (2) k = 0 closed form: (m+1)(m+2) * int_0^1 (u-t)^m (1-u) du = (1-t)^{m+2} - (m+2)(1-t)t^{m+1} - (m+1)t^{m+2} (m odd)
tv = sy.Rational(2, 5)
for m in range(1, 16, 2):
    I = sy.integrate((u - tv) ** m * (1 - u), (u, 0, 1)) * (m + 1) * (m + 2)
    cf = (1 - tv) ** (m + 2) - (m + 2) * (1 - tv) * tv ** (m + 1) - (m + 1) * tv ** (m + 2)
    print(f"(2) k=0, m={m:2d}: integral*(m+1)(m+2) = {float(I):+.4e}, closed form = {float(cf):+.4e}, equal: {sy.simplify(I-cf)==0}")

# (3) k = 1, odd m: exact values for m <= 15 and the crude bound for m >= 17
for m in range(1, 17, 2):
    I = sy.integrate((u - tv) ** m * u * (1 - u) ** 2, (u, 0, 1))
    print(f"(3) k=1, m={m:2d}: int (u-2/5)^m u(1-u)^2 du = {I} = {float(I):+.4e}")
print("(3) crude bound: LHS >= 0.009*0.05*0.45^m, RHS <= (4/27)*0.4^(m+1)/(m+1); ratio LHS/RHS for m = 17..41 odd:",
      [round(0.009 * 0.05 * 0.45 ** m / ((4 / 27) * 0.4 ** (m + 1) / (m + 1)), 2) for m in range(17, 43, 2)])

# (4) the pointwise lemma: for k >= t/(1-2t), w_k(t+x) >= w_k(t-x) on [0,t]  (numerical spot check)
for tt in (0.4, 0.45, 0.3):
    kmin = int(np.ceil(tt / (1 - 2 * tt) - 1e-12))
    xs = np.linspace(0, tt, 2001)[:-1]
    worst = min(np.min((k * np.log(tt + xs) + (k + 1) * np.log(1 - tt - xs)) - (k * np.log(tt - xs) + (k + 1) * np.log(1 - tt + xs)))
                for k in range(kmin, kmin + 40))
    print(f"(4) t={tt}: k_min = {kmin}; min over k in [k_min,k_min+40), x in [0,t) of log w(t+x)-log w(t-x) = {worst:.3e}")

# (5) the span{|0^n>, W_n} family: closed 2x2 form vs exact integer computation
s = Fr(2, 5)
for n in (4, 6, 8, 12, 20, 30):
    B = basis(n); D = len(B); pos = {tt: i for i, tt in enumerate(B)}
    i0 = pos[(n, 0, 0)]; i1 = pos[(n - 1, 1, 0)]
    M = [[(1 - s) ** 2, -s * (1 - s)], [-s * (1 - s), ((1 - s) ** 2 + (n - 1) * (1 + s * s)) / n]]
    a, b = 3, -1  # test vector C = a|0><0| + b|W><W| (normalised basis)
    pred = (M[0][0] * a * a + 2 * M[0][1] * a * b + M[1][1] * b * b) * (1 - s) ** (n - 2)
    # unnormalised coefficients: |W> = d_{(n-1,1,0)}/sqrt(n)  -> |W><W| = |d><d|/n ; scale by n
    c = np.zeros((D, D), dtype=object); c[i0, i0] = a * n; c[i1, i1] = b
    qe, F = q_exact_real_imag(c, None, n, s)
    ne = norm2_exact(c, None, n)
    lam = (M[0][0] + M[1][1] - ((M[0][0] - M[1][1]) ** 2 + 4 * M[0][1] ** 2) ** 0.5) / 2 if False else None
    Mf = np.array([[float(x) for x in r] for r in M])
    lmin = np.linalg.eigvalsh(Mf)[0] * float((1 - s) ** (n - 2))
    print(f"(5) n={n:2d}: exact q/(n^2) = {qe / n**2}  formula = {pred}  equal: {qe / n**2 == pred};  "
          f"lambda_min(M_n)(1-s)^(n-2) = {lmin:.6e};  min_k gamma = {float(min(gamma(n,k,s) for k in range(n+1))):.6e}")
