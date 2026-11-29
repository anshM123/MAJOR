"""Exact form of the one-copy obstruction at z=|0,1>: Schur complement S = rho - X C(zz)^{-1} X^dag (a=c=1)."""
import sympy as sp, sys
d = int(sys.argv[1])
b, e = sp.symbols('b e', real=True)
def ket(i): v = sp.zeros(d, 1); v[i] = 1; return v
def kb(i, j): return ket(i)*ket(j).T
I = sp.eye(d)
def L(X): return X.trace()*I + b*X.T
def M(X): return X.trace()*I + e*X
def C(xs):  # xs list of (coef, (i,j),(k,l)) meaning |ij><kl|
    return sum((cf*sp.kronecker_product(L(kb(i, k)), M(kb(j, l))) for cf, (i, j), (k, l) in xs), sp.zeros(d*d))
uu = [(1, (i, i), (j, j)) for i in range(d) for j in range(d)]
zu = [(1, (0, 1), (j, j)) for j in range(d)]
zz = [(1, (0, 1), (0, 1))]
R = C(uu); X = C(zu); Z = C(zz)
S = sp.simplify(R - X*Z.inv()*X.T)
# S is block diagonal in the output charge sectors; print its distinct eigenvalues
ev = S.eigenvals()
for k, v in ev.items():
    print(v, sp.factor(sp.simplify(k)))
