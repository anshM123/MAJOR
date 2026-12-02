# adversarial test of family P1x_A:  sum_k|zA(k)| + c*||sigma||_F <= DAU*DAV + sqrt(E0A*E1A), c=1/4 ; and split AMAH2(1)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np
from scipy.optimize import minimize
from fam2 import fam
K=int(sys.argv[1]); mode=sys.argv[2]; starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
def unpack(x):
    c=lambda o: (x[o:o+4]+1j*x[o+4:o+8]).reshape(2,2)
    return c(0),c(8),[c(16+8*k) for k in range(K)],[c(16+8*K+8*k) for k in range(K)]
def slack(x):
    r=fam(*unpack(x))
    if mode=='FAx':
        l=np.abs(r['zA']).sum()+0.25*np.linalg.norm(r['sig']); R=r['DAU']*r['DAV']+np.sqrt(r['E0A']*r['E1A'])
    elif mode=='FAx_diag':
        l=np.abs(r['zA']).sum()+0.25*np.abs(np.diag(r['sig'])).sum(); R=r['DAU']*r['DAV']+np.sqrt(r['E0A']*r['E1A'])
    elif mode=='split1':
        l=sum(np.abs(r['z'+S]).sum() for S in ['A','B','AB'])
        R=r['DAU']*r['DAV']+r['DBU']*r['DBV']+np.sqrt(sum(r['E0'+S] for S in ['A','B','AB'])*sum(r['E1'+S] for S in ['A','B','AB']))
    return (R-l)/R
best=9
for s in range(starts):
    r=minimize(slack,rng.standard_normal(16+16*K),method='L-BFGS-B',options=dict(maxiter=3000))
    best=min(best,r.fun)
print(mode,'K',K,'min rel slack %.3e'%best,flush=True)
