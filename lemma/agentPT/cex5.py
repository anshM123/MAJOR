"""Exact counterexample to PT at n = 5: a rank-2 PROJECTOR (times 1/18), real, qubit-supported.
   C = |v><v| + |Fv><Fv|,  F = X^{(x)5} (flip all bits),
   v = 3|10011> - |00111> + |01011> + |01101> - |01110> + |10101> - |10110> - |11001> + |11010> + |11100>
"""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np
from fractions import Fraction as Fr
from exactlib import exact_pt
n=5; D=32
def ket(s): v=np.zeros(D,dtype=np.int64); v[int(s,2)]=1; return v
coef={'10011':3,'00111':-1,'01011':1,'01101':1,'01110':-1,'10101':1,'10110':-1,'11001':-1,'11010':1,'11100':1}
v=sum(c*ket(s) for s,c in coef.items()); Fv=v[::-1].copy()
oi=lambda u:(u.astype(object),np.zeros(D,dtype=np.int64).astype(object))
r=exact_pt(oi(v),oi(Fv),oi(v),oi(Fv),n,2,verbose=True)
R=r['Rex']; q=r['qex']; mu=r['muex']; N=r['Nex']
print('exact R/(mu N):',[[str(R[j][k].al/(mu*N))+('+%s t'%(R[j][k].be/(mu*N)) if R[j][k].be else '') for k in range(3)] for j in range(3)])
print('exact q/(mu N) =',q/(mu*N),'  (3/2) q/(mu N) =',Fr(3,2)*q/(mu*N))
