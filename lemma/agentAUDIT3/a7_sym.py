"""a7: symbolic checks (sympy) of the hand algebra: Lemma R constants, TWB Thm A identity, OVR [A5] sum,
SHD thinning closed forms and Sp shift identities, POL Klein pair identity."""
import sympy as sp

t, s, e, Fc, Bc, Bs, mu = sp.symbols('t s e F_c B_c B_s mu', real=True)
lam = 1 + 2 * t; kap = (1 - t) / t
h = lambda k: kap * (lam ** k - 1)
h1, h2 = sp.simplify(h(1)), sp.simplify(h(2))
D = sp.factor(h2 - h1)
rho = sp.simplify((1 - h1) / D)
print("h1 =", h1, " h2 =", sp.factor(h2), " D =", D, " rho =", sp.factor(rho))
print("d rho/dt numerator:", sp.factor(sp.numer(sp.together(sp.diff(rho, t)))), "  denominator:", sp.factor(sp.denom(sp.together(sp.diff(rho, t)))))
r2 = 1 / sp.sqrt(2)
print("rho(1/sqrt2) - (1 - 1/sqrt2) =", sp.nsimplify(sp.simplify(rho.subs(t, r2) - (1 - r2))))
G_half = sp.simplify(h1 * sp.Rational(1, 2) - 1 + sp.sqrt(sp.Rational(1, 2)))
print("G(1/2) =", G_half, " (claimed 1/sqrt2 - t)")
sstar = 1 / (2 * (1 - rho))
print("s*(1/sqrt2) =", sp.nsimplify(sp.simplify(sstar.subs(t, r2))), "; (1+rho)s* at 1/sqrt2 =", sp.nsimplify(sp.simplify(((1 + rho) * sstar).subs(t, r2))))
# Theorem A identity
F = 2 * e / t + (1 + e) * Fc; B = Bc * Bs
print("TWB Thm A identity residual:", sp.simplify(F + 2 * B - ((1 + e) * (Fc + 2 * Bc) + 2 * (e / t - Bc * (1 + e - Bs)))))
# OVR [A5]
for k in range(1, 8):
    lhs = sum(sp.binomial(k, j) * t ** (j - 1) for j in range(1, k + 1, 2))
    assert sp.simplify(lhs - ((1 + t) ** k - (1 - t) ** k) / (2 * t)) == 0
print("OVR [A5] odd-subset sum identity: OK k=1..7")
# SHD thinning closed forms
c1 = lambda k: (-1) ** k * (lam ** k - 1) + 2 * t * (k % 2)
c2 = lambda k: (-1) ** k * (lam ** k - 1) + 2 * t ** k * (k % 2)
c3 = lambda k: (-1) ** k * (lam ** k - 1) - 2 * t * (k % 2)
ok = True
for m in range(1, 9):
    g1 = sp.expand(sum(sp.binomial(m, k) * c1(k) for k in range(m + 1)) / 2 ** m)
    g2 = sp.expand(sum(sp.binomial(m, k) * c2(k) for k in range(m + 1)) / 2 ** m)
    g3 = sp.expand(sum(sp.binomial(m, k) * c3(k) for k in range(m + 1)) / 2 ** m)
    ok &= sp.simplify(g1 - (t + (-t) ** m)) == 0
    ok &= sp.simplify(g2 - ((-t) ** m + ((1 + t) ** m - (1 - t) ** m) / 2 ** m)) == 0
    ok &= sp.simplify(g3 - ((-t) ** m - t)) == 0
print("SHD thinning closed forms m=1..8:", ok)
# Sp shift identities, even m
ok = True
for m in [2, 4, 6]:
    for k in range(0, 7):
        L = lam ** m
        ok &= sp.simplify(c1(k + m) - L * c1(k) - ((-1) ** k * (L - 1) + 2 * t * (1 - L) * (k % 2))) == 0
        ok &= sp.simplify(c2(k + m) - L * c2(k) - ((-1) ** k * (L - 1) + 2 * t ** k * (t ** m - L) * (k % 2))) == 0
        ok &= sp.simplify(c3(k + m) - L * c3(k) - ((-1) ** k * (L - 1) + 2 * t * (L - 1) * (k % 2))) == 0
print("SHD Sp shift identities:", ok)
print("SHD Sp: (1-t) lam^2 - 1 =", sp.factor((1 - t) * lam ** 2 - 1), " root check at sqrt3/2:", sp.simplify(((1 - t) * lam ** 2 - 1).subs(t, sp.sqrt(3) / 2)))
# POL Klein pair identity: w_n + w_M = Q_k + Q_l, with Q_m = mu^T P_m mu
m0, m1, m2, m3 = sp.symbols('m0:4', nonnegative=True)
mv = [m0, m1, m2, m3]
Q = [sum(mv[i] * mv[i ^ m] for i in range(4)) for m in range(4)]
w = [sp.Rational(1, 2) * sum(Q) - Q[m] for m in range(4)]
ok = sp.expand(sum(Q) - sum(mv) ** 2) == 0
for M in range(4):
    for n in range(4):
        if n != M:
            k, l = [x for x in range(4) if x not in (n, M)]
            ok &= sp.expand(w[n] + w[M] - Q[k] - Q[l]) == 0
print("POL Klein: sum Q = s^2 and w_n + w_M = Q_k + Q_l:", ok, "; Q0 - Q1 =", sp.factor(Q[0] - Q[1]))
