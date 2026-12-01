"""Independent check of the n=2 SCI violation: brute-force min over x,y of R_1(<x|_i C|y>_i) with scipy, numpy only."""
import numpy as np, sys
from scipy.optimize import minimize
sys.path.insert(0,'/home/user/anshm123/werner-npt-research/contraction-notes/code')
import werner as W
s=0.4
C=np.load(sys.argv[1]); C=C/np.linalg.norm(C)
print('rank (sv):',np.round(np.linalg.svd(C,compute_uv=False)[:3],6))
R2=W.q_direct(C,2,s); print('R_2 =',R2,' mu_2 =',(1-2*s)*(1-s))
rng=np.random.default_rng(0); best=np.inf
def f(p,i):
    x=p[:3]+1j*p[3:6]; y=p[6:9]+1j*p[9:]
    X=W.contract(C,2,i,x,y); n2=np.vdot(X,X).real
    return W.q_direct(X,1,s)/n2 if n2>1e-12 else 10
for i in range(2):
    for k in range(300):
        r=minimize(f,rng.standard_normal(12),args=(i,),method='BFGS'); best=min(best,r.fun)
print('min contraction R_1 =',best,' SCI ratio R_2/((1-s) min) =',R2/((1-s)*best))
