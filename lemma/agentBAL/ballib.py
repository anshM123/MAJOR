import numpy as np, itertools
d=3
def apply_Ms(T,n,s=0.5):
    """T: operator as array shape (3,)*n+(3,)*n ; apply M_s at every site."""
    for k in range(n):
        tr=np.trace(T,axis1=k,axis2=n+k)  # removes axes k and n+k
        idx=[slice(None)]*(2*n)
        # rebuild tr (x) I at site k
        add=np.expand_dims(np.expand_dims(tr,k),n+k)*np.eye(d).reshape([1]*k+[d]+[1]*(n-1)+[d]+[1]*(n-k-1))
        T=T-s*add
    return T
def b_form(X,Y,n,s=0.5):
    Xt=X.reshape((d,)*(2*n)); Yt=Y.reshape((d,)*(2*n))
    return np.vdot(Xt,apply_Ms(Yt,n,s)).real if np.isrealobj(X) and np.isrealobj(Y) else np.vdot(Xt,apply_Ms(Yt,n,s))
def q(X,n,s=0.5): return np.real(b_form(X,X,n,s))
def ratio(X,n): return q(X,n)/np.linalg.norm(X)**2
def click_law(X,n):
    """law of K for vec X under P_Omega at every site; via generating fn E z^K = <X, M_{(1-z)/3}^n X>/|X|^2"""
    zs=np.arange(n+1,dtype=float)
    vals=[np.real(b_form(X,X,n,(1-z)/3))/np.linalg.norm(X)**2 for z in zs]
    V=np.vander(zs,n+1,increasing=True)
    return np.linalg.solve(V,np.array(vals))
def ptr_keep(rho_vec,n,keep):
    psi=rho_vec.reshape((d,)*n); other=[i for i in range(n) if i not in keep]
    m=np.tensordot(psi,psi.conj(),axes=(other,other))
    k=len(keep); return m.reshape(d**k,d**k)
def balance_defect(V,n):
    """V: (3^n, r) orthonormal columns; strong balance defect max over sites"""
    r=V.shape[1]; dmax=0
    for s in range(n):
        for i in range(r):
            for j in range(r):
                a=V[:,i].reshape((d,)*n); b=V[:,j].reshape((d,)*n)
                other=[t for t in range(n) if t!=s]
                m=np.tensordot(a,b.conj(),axes=(other,other))
                target=(np.vdot(V[:,j],V[:,i]))*np.eye(d)/3
                dmax=max(dmax,np.abs(m-target).max())
    return dmax
