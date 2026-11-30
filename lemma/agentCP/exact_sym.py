# symbolic Q(C') for the exact family as a function of tau (sympy), test operator C' = x1 y2^T - x2 y1^T
import sympy as sp, itertools
import exact_cex as E
t=sp.symbols('tau',positive=True)
E.Fr=lambda a,b=1: sp.Rational(a,b)
n=3; d=3
def kron(a,b): return [x*y for x in a for y in b]
R=lambda v:[sp.Rational(a.numerator,a.denominator) for a in v]
xi1,eta1,w,nu,mu=map(R,(E.xi1,E.eta1,E.w,E.nu,E.mu))
e0=[1,0,0]; e1=[0,1,0]
x1=[a+t*b for a,b in zip(kron(e0,xi1),kron(e1,mu))]; y1=[a+t*b for a,b in zip(kron(e1,eta1),kron(e0,nu))]
x2=kron(e1,w); y2=kron(e0,w)
def ptr(C,J):
    keep=[s for s in range(n) if s not in J]; out={}
    for I in itertools.product(range(d),repeat=n):
        for K in itertools.product(range(d),repeat=n):
            if any(I[s]!=K[s] for s in J): continue
            a=C[sum(I[s]*d**(n-1-s) for s in range(n))][sum(K[s]*d**(n-1-s) for s in range(n))]
            if a==0: continue
            key=(tuple(I[s] for s in keep),tuple(K[s] for s in keep)); out[key]=out.get(key,0)+a
    return out
allJ=[J for r in range(n+1) for J in itertools.combinations(range(n),r)]
Cp=[[x1[i]*y2[j]-x2[i]*y1[j] for j in range(27)] for i in range(27)]
Q=sp.expand(sum((-1)**len(J)*sum(sp.expand(a**2) for a in ptr(Cp,J).values()) for J in allJ)+sum(a**2 for r in Cp for a in r))
N=sp.expand(sum(a**2 for r in Cp for a in r))
print('Q(tau) =',sp.factor(Q)); print('|C\'|^2 =',sp.factor(N)); print('Q<0 iff tau <',[sp.nsimplify(r) for r in sp.solve(Q,t)])
C=[[x1[i]*y1[j]/t**2+2*x2[i]*y2[j] for j in range(27)] for i in range(27)]
print('slice check: ', all(sp.simplify(v)==0 for J in allJ if len(J)>=2 for v in ptr(C,J).values()))
S=sp.simplify(sum(a**2 for r in C for a in r)); S1=sp.simplify(sum(sum(a**2 for a in ptr(C,(i,)).values()) for i in range(n)))
print('2S-S1 =',sp.factor(sp.simplify(2*S-S1)))
