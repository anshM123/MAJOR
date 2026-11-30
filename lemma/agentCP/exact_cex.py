# EXACT rational counterexample to CP at n=3 (padding with |0><1| sites gives every n>=3).
# Sites: 0 (qubit levels e0,e1 used), 1,2 (qutrits). Two-site vectors written as 3x3 diagonal/coefficient matrices.
#   xi1 = (e00 + 8 e11 + 4 e22)/9,  eta1 = (8 e00 + e11 - 4 e22)/9,  w = (-2 e00 + 2 e11 + e22)/3,
#   nu = e01 + e10,  mu = -nu.
#   x1 = e0(x)xi1 + tau e1(x)mu,  y1 = e1(x)eta1 + tau e0(x)nu,  x2 = e1(x)w,  y2 = e0(x)w
#   C_tau = tau^-2 x1 y1^dag + 2 x2 y2^dag      (rank 2, on the slice for every tau>0)
# Test operator in the corner: C' = x1 y2^dag + c x2 y1^dag.
from fractions import Fraction as Fr
import itertools, sys
n=3; d=3
def vec2(coeffs):  # dict {(i,j):val} -> 9-vector
    v=[Fr(0)]*9
    for (i,j),a in coeffs.items(): v[3*i+j]+=Fr(a)
    return v
def kron(a,b): return [x*y for x in a for y in b]
e0=[Fr(1),Fr(0),Fr(0)]; e1=[Fr(0),Fr(1),Fr(0)]
xi1=vec2({(0,0):Fr(1,9),(1,1):Fr(8,9),(2,2):Fr(4,9)})
eta1=vec2({(0,0):Fr(8,9),(1,1):Fr(1,9),(2,2):Fr(-4,9)})
w=vec2({(0,0):Fr(-2,3),(1,1):Fr(2,3),(2,2):Fr(1,3)})
nu=vec2({(0,1):1,(1,0):1}); mu=[-a for a in nu]
def outer(x,y): return [[a*b for b in y] for a in x]   # real vectors: y^dag = y^T
def add(A,B,ca=Fr(1),cb=Fr(1)): return [[ca*a+cb*b for a,b in zip(r,s)] for r,s in zip(A,B)]
def ptrace(C,J):
    # C: 27x27 list; returns dict-based tensor of remaining sites
    keep=[s for s in range(n) if s not in J]
    out={}
    for I in itertools.product(range(d),repeat=n):
        for K in itertools.product(range(d),repeat=n):
            if any(I[s]!=K[s] for s in J): continue
            a=C[sum(I[s]*d**(n-1-s) for s in range(n))][sum(K[s]*d**(n-1-s) for s in range(n))]
            if a==0: continue
            key=(tuple(I[s] for s in keep),tuple(K[s] for s in keep))
            out[key]=out.get(key,Fr(0))+a
    return out
def nrm2(T): return sum(a*a for a in T.values())
allJ=[J for r in range(n+1) for J in itertools.combinations(range(n),r)]
def Dval(C): return sum((-1)**len(J)*nrm2(ptrace(C,J)) for J in allJ)
def run(tau,c):
    x1=[a+tau*b for a,b in zip(kron(e0,xi1),kron(e1,mu))]
    y1=[a+tau*b for a,b in zip(kron(e1,eta1),kron(e0,nu))]
    x2=kron(e1,w); y2=kron(e0,w)
    C=add(outer(x1,y1),outer(x2,y2),Fr(1)/(tau*tau),Fr(2))
    sl=max(nrm2(ptrace(C,J)) for J in allJ if len(J)>=2)
    S=sum(a*a for r in C for a in r)
    S1=sum(nrm2(ptrace(C,(i,))) for i in range(n))
    Cp=add(outer(x1,y2),outer(x2,y1),Fr(1),Fr(c))
    Sp=sum(a*a for r in Cp for a in r)
    Q=Dval(Cp)+Sp
    return sl,S,S1,Q,Sp
if __name__=='__main__':
    for tau in [Fr(1,100),Fr(1,10),Fr(1,5)]:
        for c in [1,-1]:
            sl,S,S1,Q,Sp=run(tau,c)
            print('tau',tau,'c',c,'max_{|J|>=2}||Tr_J C||^2 =',sl,' S1/S =',float(S1/S),' Q(C\')=',Q,'=%.6f'%float(Q),' Q/|C\'|^2=%.6f'%float(Q/Sp))
