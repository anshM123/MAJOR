import numpy as np
from scipy.optimize import minimize
s=0.4
def ket(*a):
    v=np.zeros(27);v[a[0]*9+a[1]*3+a[2]]=1;return v
def R(D,n):
    # D: 3^n x 3^n ; q=sum_J (-s)^|J| ||Tr_J D||^2
    T=D.reshape([3]*n*2); q=0
    import itertools
    for J in itertools.product([0,1],repeat=n):
        X=T
        idx=list(range(2*n))
        # trace sites in J
        k=sum(J); m=n
        Y=T
        for i in reversed(range(n)):
            if J[i]:
                Y=np.trace(Y,axis1=i,axis2=i+Y.ndim//2)
        q+=(-s)**k*np.sum(abs(Y)**2)
    return q/np.sum(abs(D)**2)
def C1():
    a=ket(0,0,0);b=ket(1,1,1);return np.outer(a,a)+np.outer(b,b)
def C2():
    x=sum(ket(a,a,0) for a in range(3)); y=sum(ket(a,(a+1)%3,0) for a in range(3))
    u=sum(ket(0,a,a) for a in range(3)); v=sum(ket(0,a,(a-1)%3) for a in range(3))
    return np.outer(x,y)+np.outer(u,v)
def contract(C,i,x,y):
    T=C.reshape([3]*6)
    T=np.tensordot(x.conj(),T,axes=([0],[i]))       # row site i
    T=np.tensordot(T,y,axes=([i+2],[0]))            # col site i (after removal shift: col axes start at 2)
    return T.reshape(9,9)
def lam_rank1(C,i,trials=40):
    best=9
    def f(p):
        x=p[0:3]+1j*p[3:6]; y=p[6:9]+1j*p[9:12]
        x=x/np.linalg.norm(x); y=y-x*(x.conj()@y)
        if np.linalg.norm(y)<1e-9: return 9
        y/=np.linalg.norm(y)
        D=contract(C,i,x,y)
        if np.sum(abs(D)**2)<1e-12: return 9
        return R(D,2)
    for t in range(trials):
        r=minimize(f,np.random.randn(12),method='Nelder-Mead',options={'maxiter':3000,'xatol':1e-9,'fatol':1e-12})
        best=min(best,r.fun)
    return best
for name,C in [('GHZ',C1()),('cyc',C2())]:
    n2=np.sum(abs(C)**2)
    print(name,'R3=',R(C,3))
    for i in range(3):
        T=C.reshape([3]*6); Tr=np.trace(T,axis1=i,axis2=i+3).reshape(9,9)
        p=np.sum(abs(Tr)**2)/n2; b=R(Tr,2)*np.sum(abs(Tr)**2)/n2
        lam=lam_rank1(C,i)
        print(' site',i,'p=%.4f b=%.4f lam_r1=%.4f  LHS=%.4f'%(p,b,lam,lam*(1-p/3)-b/15))
print('mu3=',0.2*0.36)
