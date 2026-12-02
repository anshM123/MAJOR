import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
from star3b import lhs, rhs_tn, unpack, mk
f=mk(lambda lam,r:lhs(lam,r)-rhs_tn(lam,r,1))
rng=np.random.default_rng(int(sys.argv[1])); res=[]
for s in range(int(sys.argv[2])):
    r=minimize(f,rng.standard_normal(27),method='L-BFGS-B',options={'maxiter':8000}); res.append((r.fun,r.x))
res.sort(key=lambda t:t[0]); np.set_printoptions(precision=4,suppress=True)
for v,p in res[:8]:
    lam,r=unpack(p); lam=lam/lam.sum(); r=r/np.linalg.norm(r)
    H=r.T@r; mu=np.linalg.svd(H,compute_uv=False)
    L=lam.sum(); w=np.array([L/2-lam[0],L/2-lam[1],L/2-lam[2],L/2])
    print('slk %.1e lam'%v,lam,'mu/|mu|',mu/np.linalg.norm(mu),'lam/|lam|',np.sort(lam)[::-1]/np.linalg.norm(lam),' rownorms',np.linalg.norm(r,axis=1),
          ' ell %.3f p1 %.3f'%(sum(w[i]*np.linalg.norm(r[i])**2 for i in range(4)),0.5*np.linalg.norm(lam)*np.linalg.norm(H)))
