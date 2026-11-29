"""Exact check: M_2(d) <= EP_2(d) + [P(N=2) <= 2/d^2].  1 - x^n = a(1 - xe^n) + g 1[n=2], xe = 1 - d/2."""
import sympy as sp
x,d=sp.symbols('x d'); xe=1-d/2
a=(1-x)/(1-xe); g=(1-x)*(x-xe)
for n in (0,1,2): print(n, sp.simplify(1-x**n-(a*(1-xe**n)+g*(1 if n==2 else 0))))
# lower bound: E x^N >= 1 - a*(1-0) - g*(2/d^2)   vs   E x^{N*} = (1-2(1-x)/d)(1-(1-x)/d)
print(sp.factor(sp.simplify(1-a-g*2/d**2-(1-2*(1-x)/d)*(1-(1-x)/d))))
