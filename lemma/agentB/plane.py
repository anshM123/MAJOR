# plane-restricted (R^2 per site) version: value = <v|(Phi_t + s Psi_t)(uu^T)|v>, fast
import numpy as np,sys
def apply_site(X,k,n,m,d):
    a,b,c=m; Y=b*X
    if c: Y=Y+c*np.swapaxes(X,k,n+k)
    if a:
        tr=np.trace(X,axis1=k,axis2=n+k); Z=np.multiply.outer(tr,np.eye(d))
        Z=np.moveaxis(Z,[2*n-2,2*n-1],[k,n+k]); Y=Y+a*Z
    return Y
def Fmat(u,ts,s,d):
    n=len(ts); X=np.multiply.outer(u.reshape((d,)*n),u.reshape((d,)*n))
    Y1=X.copy(); Y2=X.copy()
    for k,t in enumerate(ts):
        Y1=apply_site(Y1,k,n,(1.,-t,0.),d); Y2=apply_site(Y2,k,n,(0.,1.,-t),d)
    N=d**n; M=(Y1+s*Y2).reshape(N,N); return (M+M.T)/2
def minval(ts,s,d=2,restarts=20,iters=500,rng=np.random.default_rng(0)):
    N=d**len(ts); best=np.inf
    for r in range(restarts):
        u=rng.standard_normal(N); u/=np.linalg.norm(u); val=np.inf
        for it in range(iters):
            w,V=np.linalg.eigh(Fmat(u,ts,s,d)); v=V[:,0]
            w2,V2=np.linalg.eigh(Fmat(v,ts,s,d))
            if abs(w2[0]-val)<1e-15: val=w2[0];break
            val=w2[0]; u=V2[:,0]
        best=min(best,val)
    return best
def thresh(a,n,s,d=2):
    lo,hi=0.,1.
    for _ in range(30):
        mid=(lo+hi)/2
        if minval([a]+[mid]*(n-1),s,d)>-1e-12: lo=mid
        else: hi=mid
    return lo
if __name__=="__main__":
    print('plane check (0.7,.3,.3,.3)',minval([0.7,.3,.3,.3],1))
    for n in [2,3,4,5]:
        for s in [1,-1]:
            print(n,s,[round(thresh(a,n,s),5) for a in [0.5,0.6,0.7,0.8,0.9,1.0]],flush=True)
