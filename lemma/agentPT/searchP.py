# ansatz C = |v><v| + |Fv><Fv|  (F = X^{(x)n}), v real in Hamming sector k (k != n-k)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from scipy.optimize import minimize
from ptlib import *
n=int(sys.argv[1]); k=int(sys.argv[2]); seed=int(sys.argv[3]); starts=int(sys.argv[4])
MODE[0]='softratio'; TAU[0]=float(sys.argv[5]) if len(sys.argv)>5 else 0.01
D=2**n; d=2; rng=np.random.default_rng(seed); flip=np.arange(D)[::-1]
hw=np.array([bin(i).count('1') for i in range(D)]); m=(hw==k).astype(float)
def unpack(p):
    v=p*m; X=np.stack([v,v[flip]],1).astype(complex); return X,X.copy()
def fg(p):
    X,Y=unpack(p); L,gX,gY=loss_grad(X,Y,n,d); G=(gX+gY).real
    return L,(G[:,0]+G[flip,1])*m
best=(9,None)
for t in range(starts):
    t0=time.time(); res=minimize(fg,rng.standard_normal(D),jac=True,method='L-BFGS-B',options={'maxiter':3000})
    X,Y=unpack(res.x); I=info(X,Y,n,d)
    print('P n=%d k=%d s%d lmin/q=%.5f slack=%.5f q/mu=%.4f Rev=%s it=%d %.0fs'%(n,k,t,I['ratio'],I['slack'],I['q'],np.round(I['Rev'],3),res.nit,time.time()-t0),flush=True)
    if I['slack']<best[0]: best=(I['slack'],res.x)
np.save(f'P_n{n}_k{k}.npy',best[1])
