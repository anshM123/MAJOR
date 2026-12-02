# test (I3') row-norm strengthening and (I3) trace-norm version at d=3, normal form
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
def wn(a,b):  # Hermitian norm of a^b in Lambda^2 C^3
    return np.linalg.norm(np.cross(a,b))
def wv(a,b): return np.cross(a,b)
PAIRS=[(0,1,2),(0,2,1),(1,2,0)]   # (k,l,n)
def lhs(lam,r,mode='P1'):
    L=lam.sum(); w=np.array([L/2-lam[0],L/2-lam[1],L/2-lam[2],L/2])
    H=r.T@r
    if mode=='P1': t=0.5*np.linalg.norm(lam)*np.linalg.norm(H)
    else: t=0.5*np.sort(lam)[::-1]@np.linalg.svd(H,compute_uv=False)
    return sum(w[i]*np.linalg.norm(r[i])**2 for i in range(4))+t
def rhs_rows(lam,r): return sum(np.sqrt(lam[k]*lam[l])*(wn(r[k],r[l])+wn(r[n],r[3])) for k,l,n in PAIRS)
def rhs_tn(lam,r,sg):
    S=np.array([np.sqrt(lam[k]*lam[l])*(wv(r[k],r[l])+sg*(1 if (k,l)!=(0,2) else -1)*wv(r[n],r[3])) for k,l,n in PAIRS])
    return np.linalg.svd(S,compute_uv=False).sum()
def unpack(p):
    lam=p[:3]**2; q=p[3:15]+1j*p[15:]; return lam,q.reshape(4,3)
def mk(f):
    def o(p):
        lam,r=unpack(p); return f(lam,r)/(lam.sum()*np.linalg.norm(r)**2)
    return o
tests={'I3prime_rows':lambda lam,r:lhs(lam,r)-rhs_rows(lam,r),
       'I3_tn_plus':lambda lam,r:lhs(lam,r)-rhs_tn(lam,r,1),
       'I3_tn_minus':lambda lam,r:lhs(lam,r)-rhs_tn(lam,r,-1)}
if __name__=='__main__':
  rng=np.random.default_rng(int(sys.argv[1])); ns=int(sys.argv[2])
  for nm in sys.argv[3:]:
    f=mk(tests[nm]); best=[]
    for s in range(ns):
        r=minimize(f,rng.standard_normal(27),method='L-BFGS-B',options={'maxiter':6000}); best.append(r.fun)
    print(nm,sorted(best)[:5],flush=True)
