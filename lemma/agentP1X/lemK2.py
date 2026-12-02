import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
from lemK import parts
def K(p,sg):
    P,Q,R,U=parts(p)
    G=0.5*(np.outer(P,U)+np.outer(U,P)-np.outer(Q,R)-np.outer(R,Q))
    mu=np.linalg.svd(G,compute_uv=False)
    A0=np.linalg.norm(Q)**2+np.linalg.norm(R)**2+mu.sum()
    A1=mu[0]-mu[1]-2*sg*np.vdot(P,U).real
    pl=P[0]*U[1]-P[1]*U[0]+Q[0]*R[1]-Q[1]*R[0]
    return A0,A1,pl
def slack(p,sg):
    A0,A1,pl=K(p,sg); return (A0-np.sqrt(min(A1,0)**2+abs(pl)**2))/np.dot(p,p)
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
for sg in [1,-1]:
    best=[]
    for s in range(20):
        r=minimize(slack,rng.standard_normal(16),args=(sg,),method='L-BFGS-B',options={'maxiter':5000}); best.append(r.fun)
    print(sg,sorted(best)[:8])
# direct c-scan check of W2d-NF
def nfW(p,c):
    P,Q,R,U=parts(p); s=np.sqrt(1-c*c)
    G=0.5*(np.outer(P,U)+np.outer(U,P)-np.outer(Q,R)-np.outer(R,Q)); mu=np.linalg.svd(G,compute_uv=False)
    lam=np.sort([abs(1+c)/2,abs(1-c)/2])[::-1]
    pl=P[0]*U[1]-P[1]*U[0]+Q[0]*R[1]-Q[1]*R[0]
    return (np.linalg.norm(Q)**2+np.linalg.norm(R)**2-2*c*np.vdot(P,U).real+2*lam@mu-s*abs(pl))/np.dot(p,p)
for c in [-0.7,-0.2,0.0,0.4,0.9]:
    best=[]
    for s in range(10):
        r=minimize(nfW,rng.standard_normal(16),args=(c,),method='L-BFGS-B',options={'maxiter':5000}); best.append(r.fun)
    print('c',c,sorted(best)[:4])
