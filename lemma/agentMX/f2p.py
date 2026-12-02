# family two-point lemma test: V_pm = 2^-1/2 [e0 +- a e2, e1 +- b e2], |a|^2+|b|^2=1 ; want sum_pm sqrt(sum_k||V^T G_k V||^2) <= sqrt(sum_k ||G_k||^2)
import numpy as np, sys
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1])); worst=0
def val(p,Gs):
    a=p[0]+1j*p[1]; b=p[2]+1j*p[3]; n=np.sqrt(abs(a)**2+abs(b)**2); a/=n; b/=n
    tot=0
    for s in [1,-1]:
        V=np.array([[1,0],[0,1],[s*a,s*b]])/np.sqrt(2)
        tot+=np.sqrt(sum(np.linalg.norm(V.T@G@V)**2 for G in Gs))
    return tot/np.sqrt(sum(np.linalg.norm(G)**2 for G in Gs))
for t in range(300):
    K=rng.integers(1,5); Gs=[]
    for k in range(K):
        M=rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)); Gs.append(M+M.T)
    best=min(minimize(val,rng.standard_normal(4),args=(Gs,),method='Nelder-Mead').fun for _ in range(4))
    worst=max(worst,best)
print('max over families of min ratio (need <=1):',worst)
