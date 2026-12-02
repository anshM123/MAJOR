# restricted search: U-columns x0 = v, x1 = J v (J antiunitary, J^2=-1) => exactly orthogonal, equal norm
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from scipy.optimize import minimize
from ptlib import *
n=int(sys.argv[1]); d=int(sys.argv[2]); seed=int(sys.argv[3]); starts=int(sys.argv[4]); maxit=int(sys.argv[5])
D=d**n; h=D//2; rng=np.random.default_rng(seed)
def Jv(v): return np.concatenate([-v[h:].conj(), v[:h].conj()])
def JT(g): # conj(P^T g), P^T = [[0,I],[-I,0]]
    return np.concatenate([g[h:], -g[:h]]).conj()
def unpack(p):
    z=p[:3*D]+1j*p[3*D:]; v=z[:D]; Y=z[D:].reshape(D,2); return np.stack([v,Jv(v)],1), Y
def fg(p):
    X,Y=unpack(p); L,gX,gY=loss_grad(X,Y,n,d)
    gv=gX[:,0]+JT(gX[:,1]); g=np.concatenate([gv,gY.reshape(-1)]); return L,np.concatenate([g.real,g.imag])
worst=9
for t in range(starts):
    t0=time.time(); res=minimize(fg,rng.standard_normal(6*D),jac=True,method='L-BFGS-B',options={'maxiter':maxit})
    X,Y=unpack(res.x); I=info(X,Y,n,d); worst=min(worst,I['slack'])
    print('J n=%d s%d slack=%.6f q/mu=%.4f A/mu=%.4f Rev=%s it=%d %.0fs'%(n,t,I['slack'],I['q'],I['A'],np.round(I['Rev'],3),res.nit,time.time()-t0),flush=True)
    np.save(f'J_n{n}_d{d}_{seed}_{t}.npy',res.x)
print('WORST',worst)
