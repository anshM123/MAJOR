import torch,itertools
from cplib import *
for n in [2,3]:
    torch.manual_seed(n)
    X=orth(torch.randn(3**n,2,dtype=CD)); Y=orth(torch.randn(3**n,2,dtype=CD))
    G=Gfast(X,Y,n)
    L=torch.randn(2,2,dtype=CD)
    v=L.reshape(-1)
    q1=(v.conj()@G@v).real
    C=X@L@Y.conj().T
    q2=Dfun(C,n)+(C.abs()**2).sum()
    print(n,q1.item(),q2.item(), 'S2 check', S2(X,Y,n).item(), sum((ptrace((X@Y.conj().T).reshape((3,)*(2*n)),J,n).abs()**2).sum() for J in itertools.combinations(range(n),2)).item())
