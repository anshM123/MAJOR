"""Exact one-copy obstruction threshold alpha_1(d) at z=|01>, covariant family a=c=1.
Binding eigenvalue of the Schur complement: lam_C = d+(d+1)b+e(1+2b)-e^2(1+b) >= 0 (b>-1)."""
import sympy as sp
b, e, d, al = sp.symbols('b e d alpha', real=True)
lamA = d + b + e - e**2*(1+b)
lamB = (d + (d+1)*b + e + b*e)/(1+b)
lamC = (d + (d+1)*b + e*(1+2*b) - e**2*(1+b))/(1+b)
sq = sp.sqrt(b**4*e**4 - 2*b**4*e**2 + b**4 + 2*b**3*e**4 - 2*b**3*e**2 + 3*b**2*e**4 + 2*b**2*e**2 + 2*b*e**4 + e**4)
base = -(b**2*e**2 - b**2 + b*e**2 - 2*b*e - 2*(d+1)*b + e**2 - 2*e - 2*d)
lamP = (base + sq)/(2*(1+b)); lamM = (base - sq)/(2*(1+b))
alpha = b*e/(d+e+b)
for dv in range(3, 10):
    # maximise -alpha on lamC=0 : Lagrange
    gC = (d + (d+1)*b + e*(1+2*b) - e**2*(1+b)).subs(d, dv)
    A = alpha.subs(d, dv)
    eqs = [sp.diff(A, b)*sp.diff(gC, e) - sp.diff(A, e)*sp.diff(gC, b), gC]
    sols = sp.solve_poly_system([sp.numer(sp.together(eqs[0])), eqs[1]], b, e)
    best = None
    for s in sols:
        bv, ev = [complex(sp.N(x, 30)) for x in s]
        if abs(bv.imag) > 1e-12 or abs(ev.imag) > 1e-12: continue
        bv, ev = bv.real, ev.real
        if not (-1 < bv < 0 and ev > 0): continue
        av = float(A.subs({b: bv, e: ev}))
        others = [float(x.subs({d: dv, b: bv, e: ev})) for x in (lamA, lamB, lamP, lamM)]
        if best is None or av < best[0]: best = (av, bv, ev, others)
    # minimal polynomial of alpha_1
    print("d=%d alpha_1=%.10f alpha_1*d=%.6f b=%.6f e=%.6f other eigs(A,B,+,-)=%s" %
          (dv, best[0], best[0]*dv, best[1], best[2], [round(x, 4) for x in best[3]]), flush=True)
