# support-only (r_3=0) inequality at d=3: (L/2)|R|^2 - |L^{1/2}R|^2 + 1/2 pair(lam,mu(R^T R)) >= e2(sv(L^{1/2} R))
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
def f(p,mode):
    lam=p[:3]**2; R=(p[3:12]+1j*p[12:]).reshape(3,3); L=lam.sum()
    M=np.diag(np.sqrt(lam))@R; s=np.linalg.svd(M,compute_uv=False); e2=s[0]*s[1]+s[0]*s[2]+s[1]*s[2]
    mu=np.linalg.svd(R.T@R,compute_uv=False)
    t=0.5*np.sort(lam)[::-1]@mu if mode=='W2' else 0.5*np.linalg.norm(lam)*np.linalg.norm(mu)
    return (L/2*np.linalg.norm(R)**2-np.linalg.norm(M)**2+t-e2)/(L*np.linalg.norm(R)**2)
rng=np.random.default_rng(0)
for mode in ['W2','P1']:
    best=[]
    for s in range(12):
        r=minimize(f,rng.standard_normal(21),args=(mode,),method='L-BFGS-B',options={'maxiter':6000}); best.append(r.fun)
    print(mode,sorted(best)[:5])
