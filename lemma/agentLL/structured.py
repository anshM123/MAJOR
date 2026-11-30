# Evaluate |<x(x)b, Gamma(a(x)y)>| (geometric certificate) on all 4-tuples from a library of structured states.
import torch, itertools, sys
from lamtest import form
torch.set_default_dtype(torch.float64)
n=int(sys.argv[1]); lam=[1.]+[2*(-.5)**k for k in range(1,n+1)]
def ket(w):
    v=torch.zeros(3**n,dtype=torch.complex128); i=0
    for c in w: i=i*3+c
    v[i]=1; return v
def kron(*vs):
    out=vs[0]
    for v in vs[1:]: out=torch.kron(out,v)
    return out
e=[torch.eye(3,dtype=torch.complex128)[i] for i in range(3)]
phi=(kron(e[0],e[0])+kron(e[1],e[1])+kron(e[2],e[2]))/3**.5
lib={}
lib['0']=ket([0]*n); lib['1']=ket([1]*n); lib['01']=ket([0,1]*(n//2)+[0]*(n%2))
lib['GHZ']=(ket([0]*n)+ket([1]*n)+ket([2]*n))/3**.5
W=sum(ket([1 if j==i else 0 for j in range(n)]) for i in range(n)); lib['W']=W/W.norm()
Wc=sum(ket([0 if j==i else 1 for j in range(n)]) for i in range(n)); lib['Wc']=Wc/Wc.norm()
m=n//2; lib['phi']=kron(*([phi]*m+([e[0]] if n%2 else [])))
lib['phi1']=kron(*([phi]*m+([e[1]] if n%2 else []))) if n%2 else kron(*([phi]*(m-1)+[kron(e[1],e[1])]))
lib['phiW']=kron(phi,W.reshape(-1)[:1]*0+1) if False else None
lib={k:v for k,v in lib.items() if v is not None}
best=(0,None)
for combo in itertools.product(lib.keys(),repeat=4):
    v=form(*[lib[c] for c in combo],lam,n).abs().item()
    if v>best[0]: best=(v,combo)
print('n',n,'library size',len(lib),'max',best)
