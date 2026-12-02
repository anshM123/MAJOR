# charge-sector search: u0 in H_a, u1 in H_b, w0 in H_c, w1 in H_e (Hamming weights), a-b = c-e != 0
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, time
from scipy.optimize import minimize
from ptlib import *
n=int(sys.argv[1]); a,b,c,e=map(int,sys.argv[2].split(',')); seed=int(sys.argv[3]); starts=int(sys.argv[4])
MODE[0]=sys.argv[5] if len(sys.argv)>5 else 'softratio'; TAU[0]=float(sys.argv[6]) if len(sys.argv)>6 else 0.01
real=len(sys.argv)>7 and sys.argv[7]=='real'
D=2**n; d=2; rng=np.random.default_rng(seed)
hw=np.array([bin(i).count('1') for i in range(D)])
mX=np.stack([hw==a,hw==b],1).astype(float); mY=np.stack([hw==c,hw==e],1).astype(float)
def unpack(p):
    z=p[:4*D]+1j*p[4*D:]; return z[:2*D].reshape(D,2)*mX, z[2*D:].reshape(D,2)*mY
def fg(p):
    X,Y=unpack(p); L,gX,gY=loss_grad(X,Y,n,d)
    g=np.concatenate([(gX*mX).reshape(-1),(gY*mY).reshape(-1)])
    g=np.concatenate([g.real,0*g.imag if real else g.imag]); return L,g
best=(9,None)
for t in range(starts):
    p0=rng.standard_normal(8*D)
    if real: p0[4*D:]=0
    res=minimize(fg,p0,jac=True,method='L-BFGS-B',options={'maxiter':3000})
    X,Y=unpack(res.x); I=info(X,Y,n,d)
    print('n=%d sectors %s s%d lmin/q=%.5f slack=%.5f q/mu=%.4f Rev=%s sv=%s it=%d'%(n,sys.argv[2],t,I['ratio'],I['slack'],I['q'],np.round(I['Rev'],3),np.round(np.linalg.svd(X@Y.conj().T,compute_uv=False)[:2],3),res.nit),flush=True)
    if I['slack']<best[0]: best=(I['slack'],res.x)
np.save(f'Q_n{n}_{sys.argv[2].replace(",","")}{"_real" if real else ""}.npy',best[1])
