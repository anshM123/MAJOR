import sympy as sp, numpy as np
h1,h2,e=sp.symbols('h1 h2 e',real=True)
a,b,c,d=sp.symbols('a b c d')   # complex
ac,bc,cc,dc=sp.symbols('ac bc cc dc')  # conjugates (formal)
H=sp.Matrix([[h1,e],[e,h2]])
Z=sp.Matrix([[a,b],[c,d]]); Zd=sp.Matrix([[ac,cc],[bc,dc]])
tr=lambda M: sp.expand(M[0,0]+M[1,1])
T=tr(H*Z); Tc=T.subs({a:ac,b:bc,c:cc,d:dc},simultaneous=True)
Q=sp.expand(tr(H*Z*H*Zd)-T*Tc/2-b*bc-c*cc)
P=sp.expand((Z*H*Zd)[0,1]); Pc=sp.expand((Z*H*Zd)[1,0])
Qm=sp.expand(Q-e*(P+Pc))     # mu=-e (real)
# Hermitian matrix in basis (a,b,c,d): coefficient of xc*y
xs=[a,b,c,d]; xcs=[ac,bc,cc,dc]
M=sp.Matrix(4,4,lambda i,j: sp.expand(Qm).coeff(xcs[i]).coeff(xs[j]))
M=sp.simplify(M.subs(h2,(1+e**2)/h1))
print(M)
print('det',sp.factor(M.det()))
for k in range(1,4):
    print('minor',k,sp.factor(M[:k,:k].det()))
print('nullspace',[sp.simplify(v.T) for v in M.nullspace()])
