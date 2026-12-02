# symmetric projector family: C = |v><v| + |Fv><Fv|, v = sum_{|s|=k} f(|s ^ s*|) |s>, s* = 1^k 0^(n-k), k=(n+1)/2
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from scipy.optimize import minimize
from ptlib import *
n=int(sys.argv[1]); k=(n+1)//2; D=2**n
hw=np.array([bin(i).count('1') for i in range(D)]); star=int('1'*k+'0'*(n-k),2)
ov=np.array([bin(i&star).count('1') for i in range(D)])
def build(f):  # f: values for overlap 1..k
    v=np.zeros(D); m=hw==k; v[m]=np.array(f)[ov[m]-1]; return v
def ratio(f):
    v=build(f); X=np.stack([v,v[::-1]],1).astype(complex); I=info(X,X,n,2); return I
f0=[float(x) for x in sys.argv[2].split(',')] if len(sys.argv)>2 else [1.0]*(k-1)+[2.0]
t0=time.time(); I=ratio(f0); print('start f=',f0,'lmin/q=%.5f'%I['ratio'],'%.1fs'%(time.time()-t0),flush=True)
res=minimize(lambda f: -ratio(np.r_[f,1.0])['ratio'], np.array(f0[:-1])/f0[-1], method='Nelder-Mead',options={'xatol':1e-4,'fatol':1e-7,'maxiter':400})
f=np.r_[res.x,1.0]; I=ratio(f)
print('n=%d k=%d best f(overlap 1..k)=%s  lmin/q=%.5f slack=%.4f q/mu=%.4f Rev=%s'%(n,k,np.round(f/f.min(),4),I['ratio'],I['slack'],I['q'],np.round(I['Rev'],3)),flush=True)
