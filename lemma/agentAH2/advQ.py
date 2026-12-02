import numpy as np,sys
sys.path.insert(0,'.')
from clang import *
from scipy.optimize import minimize
t=float(sys.argv[1]); starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3])); mode=sys.argv[4] if len(sys.argv)>4 else 'ah'
def f(p):
    q=p[:36]+1j*p[36:72]; u0,u1,v0,v1=q[:9],q[9:18],q[18:27],q[27:36]
    A=np.outer(u0,v0.conj()); B=np.outer(u1,v1.conj()); N=n2(A)+n2(B)
    lam=np.exp(1j*p[72:75]) if mode=='ah' else np.ones(3)
    if t==0: val=l1(A+lam[0]*B)+l2(A+lam[1]*B)+2*s1s2(u0,u1,v0,v1)
    else: val=Qah(u0,u1,v0,v1,lam,t)/t
    return val/N
best=9
for k in range(starts):
    r=minimize(f,rng.standard_normal(75),method='L-BFGS-B',options={'maxiter':4000}); 
    if r.fun<best: best=r.fun; bp=r.x
print('t',t,mode,'min',best); np.save('bestQ_%s_%g.npy'%(mode,t),bp)
