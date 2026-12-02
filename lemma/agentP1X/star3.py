# (star) at d=3 in normal form. lam free (>=0), rows r_0..r_3 in C^3
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
CYC={1:(2,3),2:(3,1),3:(1,2)}
def mof(k,l): return l if k==0 else ({1,2,3}-{k,l}).pop()
def terms(lam,r,mode='W2'):
    d=len(lam); L=lam.sum(); w=np.array([L/2-(lam[i] if i<d else 0) for i in range(4)])
    ell=sum(w[i]*np.linalg.norm(r[i])**2 for i in range(4))
    H=r.T@r; mu=np.linalg.svd(H,compute_uv=False); ls=np.sort(lam)[::-1]
    p1=0.5*(ls@mu) if mode=='W2' else 0.5*np.linalg.norm(lam)*np.linalg.norm(mu)
    corr=0; parts=[]
    for k in range(d):
        for l in range(k+1,d):
            m=mof(k,l); i,j=CYC[m]; wd=lambda a,b:a[k]*b[l]-a[l]*b[k]
            z=wd(r[0],r[m])+wd(r[i],r[j]); parts.append(np.sqrt(lam[k]*lam[l])*abs(z)); corr+=parts[-1]
    return ell,p1,corr,parts
def unpack(p,d):
    lam=p[:d]**2; q=p[d:d+4*d]+1j*p[d+4*d:]; return lam,q.reshape(4,d)
def obj(p,d,mode):
    lam,r=unpack(p,d); e,p1,c,_=terms(lam,r,mode); return (e+p1-c)/(lam.sum()*np.linalg.norm(r)**2)
if __name__=="__main__":
    d=int(sys.argv[1]); mode=sys.argv[2]; rng=np.random.default_rng(int(sys.argv[3])); ns=int(sys.argv[4])
    res=[]
    for s in range(ns):
        r=minimize(obj,rng.standard_normal(d+8*d),args=(d,mode),method='L-BFGS-B',options={'maxiter':6000}); res.append((r.fun,r.x))
    res.sort(key=lambda t:t[0]); print(mode,'d=%d'%d,[float('%.2e'%v) for v,_ in res[:6]])
    np.set_printoptions(precision=3,suppress=True)
    for v,p in res[:4]:
        lam,r=unpack(p,d); nr=np.linalg.norm(r); e,p1,c,parts=terms(lam,r,mode)
        print('slk %.1e lam'%v,lam/lam.sum(),' row norms',np.linalg.norm(r,axis=1)/nr,' parts',np.array(parts)/(lam.sum()*nr**2),' mu',np.linalg.svd(r.T@r,compute_uv=False)/nr**2)
