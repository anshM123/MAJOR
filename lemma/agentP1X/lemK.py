import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
def parts(p):
    z=p[:8]+1j*p[8:]; return z[0:2],z[2:4],z[4:6],z[6:8]
def K(p):
    P,Q,R,U=parts(p)
    G=0.5*(np.outer(P,U)+np.outer(U,P)-np.outer(Q,R)-np.outer(R,Q))
    mu=np.linalg.svd(G,compute_uv=False)
    A0=np.linalg.norm(Q)**2+np.linalg.norm(R)**2+mu.sum()
    A1=mu[0]-mu[1]-2*np.vdot(P,U).real
    pl=P[0]*U[1]-P[1]*U[0]+Q[0]*R[1]-Q[1]*R[0]
    return A0,A1,pl
def slack(p):
    A0,A1,pl=K(p); return (A0-np.sqrt(A1**2+abs(pl)**2))/np.dot(p,p)
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
best=[]
for s in range(30):
    r=minimize(slack,rng.standard_normal(16),method='L-BFGS-B',options={'maxiter':5000}); best.append(r.fun)
print(sorted(best)[:8])
# also with c-form directly for random c
