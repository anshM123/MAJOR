import sympy as sp
b, e, A = sp.symbols('b e A')
d = 3
g = d + (d+1)*b + e*(1+2*b) - e**2*(1+b)
al = b*e/(d+e+b)
lag = sp.numer(sp.together(sp.diff(al, b)*sp.diff(g, e) - sp.diff(al, e)*sp.diff(g, b)))
h = A*(d+e+b) - b*e
r1 = sp.resultant(g, h, e); r2 = sp.resultant(lag, h, e)
R = sp.resultant(r1, r2, b)
fac = sp.factor_list(sp.Poly(R, A))
for f, m in fac[1]:
    rts = [r for r in sp.Poly(f, A).nroots(n=15) if abs(sp.im(r)) < 1e-12]
    print(f.as_expr() if sp.Poly(f,A).degree() < 9 else ('deg', sp.Poly(f,A).degree()), [sp.re(r) for r in rts])
