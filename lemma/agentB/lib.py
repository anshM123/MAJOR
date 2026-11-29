import numpy as np
# per-site covariant map  X -> a Tr(X) I + b X + c X^T   given as triple (a,b,c)
PHI=(1.,-.5,0.); PSI=(0.,1.,-.5)
def apply_site(X,k,n,m):
    a,b,c=m
    # X: tensor with 2n indices (i1..in, j1..jn)
    Y=b*X
    if c: Y=Y+c*np.swapaxes(X,k,n+k)
    if a:
        tr=np.trace(X,axis1=k,axis2=n+k)  # removes two axes
        # rebuild with identity
        I=np.eye(3)
        Z=np.multiply.outer(tr,I)  # axes: remaining(2n-2) + (k,n+k)
        # move last two axes into positions k and n+k
        Z=np.moveaxis(Z,[2*n-2,2*n-1],[k,n+k])
        Y=Y+a*Z
    return Y
def apply_prod(X,maps):
    n=len(maps)
    for k,m in enumerate(maps): X=apply_site(X,k,n,m)
    return X
def outer_t(u,v,n):
    return np.multiply.outer(u.reshape((3,)*n),v.reshape((3,)*n))
def Pmap(u,n,s=+1,maps1=None,maps2=None):
    X=outer_t(u,u,n)
    maps1=maps1 or [PHI]*n; maps2=maps2 or [PSI]*n
    Y=apply_prod(X,maps1)+s*apply_prod(X,maps2)
    N=3**n
    return Y.reshape(N,N)
def F_comb(u,n,terms):
    # terms: list of (coef, maps)
    X=outer_t(u,u,n); N=3**n
    Y=sum(c*apply_prod(X,m) for c,m in terms)
    return Y.reshape(N,N)
def minimize(n,terms,restarts=20,iters=300,rng=None,u0=None):
    rng=rng or np.random.default_rng()
    best=(np.inf,None,None); N=3**n
    for r in range(restarts):
        u=rng.standard_normal(N) if u0 is None else u0.copy(); u/=np.linalg.norm(u)
        val=np.inf
        for it in range(iters):
            M=F_comb(u,n,terms); M=(M+M.T)/2
            w,V=np.linalg.eigh(M); v=V[:,0]
            Mv=F_comb(v,n,terms); Mv=(Mv+Mv.T)/2
            w2,V2=np.linalg.eigh(Mv); 
            if abs(w2[0]-val)<1e-14: val=w2[0]; break
            val=w2[0]; u=V2[:,0]
        if val<best[0]: best=(val,u,v)
    return best
