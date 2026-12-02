# ansatz C = (x0 x1^T + x1 x0^T) X^{(x)n}, real, x0 in H_a, x1 in H_b (Hamming sectors; a=b+1 typical; 'all' = no sector)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from scipy.optimize import minimize
from ptlib import *
n=int(sys.argv[1]); sec=sys.argv[2]; seed=int(sys.argv[3]); starts=int(sys.argv[4])
MODE[0]='softratio'; TAU[0]=float(sys.argv[5]) if len(sys.argv)>5 else 0.01
D=2**n; d=2; rng=np.random.default_rng(seed); flip=np.arange(D)[::-1]
hw=np.array([bin(i).count('1') for i in range(D)])
if sec=='all': mX=np.ones((D,2))
else:
    a,b=map(int,sec.split(',')); mX=np.stack([hw==a,hw==b],1).astype(float)
def unpack(p):
    X=p.reshape(D,2)*mX; Y=X[flip][:,::-1]; return X.astype(complex),Y.astype(complex)
def fg(p):
    X,Y=unpack(p); L,gX,gY=loss_grad(X,Y,n,d)
    # Y[i,c] = X[flip[i], 1-c]  -> dL/dX[j,c] += gY[flipinv[j],1-c]; flip is an involution
    g=(gX.real+gY[flip][:,::-1].real)*mX
    return L,g.reshape(-1)
best=(9,None)
for t in range(starts):
    t0=time.time(); res=minimize(fg,rng.standard_normal(2*D),jac=True,method='L-BFGS-B',options={'maxiter':3000})
    X,Y=unpack(res.x); I=info(X,Y,n,d)
    print('F n=%d sec=%s s%d lmin/q=%.5f slack=%.5f q/mu=%.4f Rev=%s it=%d %.0fs'%(n,sec,t,I['ratio'],I['slack'],I['q'],np.round(I['Rev'],3),res.nit,time.time()-t0),flush=True)
    if I['slack']<best[0]: best=(I['slack'],res.x)
np.save(f'F_n{n}_{sec.replace(",","")}.npy',best[1])
