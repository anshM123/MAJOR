import numpy as np, itertools, sys
from scipy.optimize import minimize
n=int(sys.argv[1]); d=3; t=float(sys.argv[4]); rng=np.random.default_rng(int(sys.argv[2])); starts=int(sys.argv[3]); D=d**n
subsets=[S for S in itertools.product([0,1],repeat=n)]
def swapK(vec,K):
    T=vec.reshape([d]*(2*n)); perm=list(range(2*n))
    for j in range(n):
        if K[j]: perm[j],perm[n+j]=n+j,j
    return T.transpose(perm).reshape(-1)
def fK(a,b,c,dd,K): return np.vdot(np.kron(a,b),swapK(np.kron(c,dd),K))
def quantities(u0,u1,v0,v1):
    F_cross={K:fK(u0,v1,u1,v0,K) for K in subsets}; F0={K:fK(u0,v0,u0,v0,K) for K in subsets}; F1={K:fK(u1,v1,u1,v1,K) for K in subsets}
    def sector(F,S):
        return t**sum(S)*sum((-1)**sum(K)*F[K] for K in subsets if all(K[j]<=S[j] for j in range(n)))
    zs=[sector(F_cross,S) for S in subsets if sum(S)>0]
    e0=sum(sector(F0,S) for S in subsets if sum(S)>0).real; e1=sum(sector(F1,S) for S in subsets if sum(S)>0).real
    DU=np.sqrt(max(np.vdot(u0,u0).real*np.vdot(u1,u1).real-abs(np.vdot(u0,u1))**2,0)); DV=np.sqrt(max(np.vdot(v0,v0).real*np.vdot(v1,v1).real-abs(np.vdot(v0,v1))**2,0))
    return zs,e0,e1,DU,DV
def unpack(p):
    vs=[]
    for k in range(4):
        x=p[2*D*k:2*D*k+D]+1j*p[2*D*k+D:2*D*(k+1)]; vs.append(x/np.linalg.norm(x))
    return vs
def ahslack(p):
    zs,e0,e1,DU,DV=quantities(*unpack(p)); return t*DU*DV+np.sqrt(max(e0,0)*max(e1,0))-sum(abs(z) for z in zs)
def ceslack(p):
    zs,e0,e1,DU,DV=quantities(*unpack(p)); return t*DU*DV+np.sqrt(max(e0,0)*max(e1,0))-abs(sum(zs))
# sanity: CE at n=2 should hold (proved); AH adversarial
for name,f in [('H (homog CE)',ceslack),('AH',ahslack)]:
    best=9
    for k in range(starts):
        r=minimize(f,rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':1500}); best=min(best,r.fun)
    print('n=%d %s min slack over %d starts: %.6g'%(n,name,starts,best),flush=True)
