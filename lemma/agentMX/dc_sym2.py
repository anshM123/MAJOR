import sympy as sp
h1,h2,n,nc=sp.symbols('h1 h2 n nc')
a,b,c,d,ac,bc,cc,dc=sp.symbols('a b c d ac bc cc dc')
H=sp.Matrix([[h1,n],[nc,h2]]); Hc=sp.Matrix([[h1,nc],[n,h2]])  # entrywise conjugate of H
Z=sp.Matrix([[a,b],[c,d]]); Zc=sp.Matrix([[ac,bc],[cc,dc]]); Zd=Zc.T
tr=lambda M: sp.expand(M[0,0]+M[1,1])
T=tr(H*Z); Tc=tr(Hc*Zc)
Q=sp.expand(tr(H*Z*H*Zd)-T*Tc/2-b*bc-c*cc)
P=sp.expand((Z*H*Zd)[0,1]); Pc=sp.expand((Zc*Hc*Z.T)[0,1])
v=sp.expand(tr(H*sp.diag(1,-1)*Z)); vc=sp.expand(tr(Hc*sp.diag(1,-1)*Zc))
for al,alc in [(-n,-nc),(-nc,-n)]:
    expr=sp.expand(Q+al*P+alc*Pc-v*vc/2)
    print(al, sp.factor(expr.subs(h2,(1+n*nc)/h1)))
# coefficient matrices (row = conjugated variable, column = variable), with h1*h2 = 1 + n*nc imposed at the end
xs=[a,b,c,d]; xcs=[ac,bc,cc,dc]
def cm(expr): return sp.Matrix(4,4,lambda i,j: sp.expand(expr).coeff(xcs[i]).coeff(xs[j]))
print('Q   =',cm(Q)); print('P   =',cm(P)); print('vv*/2 =',cm(v*vc/2))
print('identity Q - conj(n) P - n conj(P) - |v|^2/2 :',sp.simplify((cm(Q)-nc*cm(P)-n*cm(Pc)-cm(v*vc/2)).subs(h2,(1+n*nc)/h1)))
