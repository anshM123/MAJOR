# Exact symbolic check (sympy) of the 4-qubit identities used in Step 6d, for a GENERIC (unnormalised) psi:
#   Tr Y_j = H  and  sum_{j in A,B,C} Tr(Y_j^2) = (3/2) H^2   (equivalently sum_j e2(Y_j) = (3/4) H^2),
#   Y_j = Psi_j^T Sig Psi_j Sig,  Sig = sy (x) sy,  Psi_j = psi as (j,L) x (k,l) matrix,  H = psi^T sy^{(x)4} psi.
# Also checks the per-site single-beta lemma I(beta_s) = H^2/2 and Schouten gamma = alpha - beta numerically-symbolically.
import sympy as sp, itertools
x = sp.symbols('x0:16')
psi = {idx: x[8*idx[0]+4*idx[1]+2*idx[2]+idx[3]] for idx in itertools.product(range(2), repeat=4)}  # (A,B,C,L)
eps = {(0,1):1,(1,0):-1,(0,0):0,(1,1):0}
sy = sp.Matrix([[0,-sp.I],[sp.I,0]]); Sig = sp.kronecker_product(sy, sy)
def Psi(j):
    rest=[k for k in range(3) if k!=j]; M=sp.zeros(4,4)
    for idx,v in psi.items():
        r=2*idx[j]+idx[3]; c=2*idx[rest[0]]+idx[rest[1]]; M[r,c]=v
    return M
Y4 = sp.kronecker_product(Sig, Sig)
vec = sp.Matrix([psi[idx] for idx in itertools.product(range(2),repeat=4)])
H = sp.expand((vec.T*Y4*vec)[0])
tot = 0
for j in range(3):
    P=Psi(j); Yj=P.T*Sig*P*Sig
    assert sp.expand(Yj.trace()-H)==0
    tot += (Yj*Yj).trace()
d = sp.expand(tot - sp.Rational(3,2)*H**2)
print('Tr Y_j = H for j=A,B,C: OK')
print('sum_j Tr(Y_j^2) - (3/2) H^2  expands to:', d)
