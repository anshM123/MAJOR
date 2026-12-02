"""Exact certificates for the symmetric projector family (odd n, k=(n+1)/2):
   C = |v><v| + |Fv><Fv|,  F = X^{(x)n},  v = sum_{|s|=k} f(|s AND s*|) |s>,  s* = 1^k 0^(n-k).
   usage: cexsym.py n f1,...,fk   (integers; f_j = coefficient for overlap j)"""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from fractions import Fraction as Fr
from exactlib import exact_pt
n=int(sys.argv[1]); f=[int(x) for x in sys.argv[2].split(',')]; k=(n+1)//2; D=2**n
hw=np.array([bin(i).count('1') for i in range(D)]); star=int('1'*k+'0'*(n-k),2)
ov=np.array([bin(i&star).count('1') for i in range(D)])
v=np.zeros(D,dtype=np.int64); m=hw==k; v[m]=np.array(f)[ov[m]-1]; Fv=v[::-1].copy()
oi=lambda u:(u.astype(object),np.zeros(D,dtype=np.int64).astype(object))
t0=time.time(); r=exact_pt(oi(v),oi(Fv),oi(v),oi(Fv),n,2,verbose=True)
R=r['Rex']; q=r['qex']; mu=r['muex']; N=r['Nex']
print('exact diag R/(mu N):',[str(R[j][j].al/(mu*N)) for j in range(3)],' offdiag zero:',all(R[i][j].al==0 and R[i][j].be==0 for i in range(3) for j in range(3) if i!=j))
print('exact q/(mu N) =',q/(mu*N),'  (3/2)q/(mu N) =',Fr(3,2)*q/(mu*N),'  lmin/q =',float(R[0][0].al/q), ' (%.0fs)'%(time.time()-t0))
