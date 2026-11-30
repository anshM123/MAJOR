"""Rank-1 (dyad) C=uv^dag on the M-slice (t_J=0 for |J|=M+1, penalised), larger n.  t_J = Tr(rho_J^u rho_J^v).
usage: n M s starts"""
import numpy as np, sys, itertools
from scipy.optimize import minimize
n=int(sys.argv[1]); M=int(sys.argv[2]); s=float(sys.argv[3]); starts=int(sys.argv[4])
subs=[J for k in range(M+2) for J in itertools.combinations(range(n),k)]
def rho(T,J):
    Jc=[i for i in range(n) if i not in J]
    X=np.moveaxis(T,list(J)+Jc,list(range(n))).reshape(3**len(J),-1)
    return X@X.conj().T, X
def vals(u,v,mu):
    U=u.reshape([3]*n); V=v.reshape([3]*n); nu=np.vdot(u,u).real; nv=np.vdot(v,v).real
    tot=0; gu=np.zeros_like(U); gv=np.zeros_like(V); tl={}
    for J in subs:
        k=len(J); c=(-s)**k if k<=M else mu
        Jc=[i for i in range(n) if i not in J]; perm=list(J)+Jc
        ru,Xu=rho(U,J); rv,Xv=rho(V,J); t=np.vdot(ru,rv).real   # Tr(ru rv) (Hermitian)
        tl[J]=t/(nu*nv); tot+=c*t
        Gu=(rv.T@Xu) if False else (rv@Xu)   # d t / d conj(u) = (rho_v (x) I) u  (rho_v acting on J)
        Gv=ru@Xv
        inv=np.argsort(perm)
        gu+=c*np.transpose(Gu.reshape([3]*n),inv); gv+=c*np.transpose(Gv.reshape([3]*n),inv)
    f=tot/(nu*nv); gu=(gu.reshape(-1)/(nu*nv)-f*u/nu); gv=(gv.reshape(-1)/(nu*nv)-f*v/nv)
    return f,2*gu,2*gv,tl
D=3**n
def obj(x,mu):
    u=x[:D]+1j*x[D:2*D]; v=x[2*D:3*D]+1j*x[3*D:]
    f,gu,gv,_=vals(u,v,mu); return f,np.concatenate([gu.real,gu.imag,gv.real,gv.imag])
rng=np.random.default_rng(n*7+M)
for st in range(starts):
    x=rng.standard_normal(4*D)
    for mu in [1,10,100,1e3]:
        o=minimize(obj,x,args=(mu,),jac=True,method='L-BFGS-B',options={'maxiter':20000,'gtol':1e-10,'ftol':1e-14}); x=o.x
    u=x[:D]+1j*x[D:2*D]; v=x[2*D:3*D]+1j*x[3*D:]; f,_,_,tl=vals(u,v,0)
    pen=sum(t for J,t in tl.items() if len(J)==M+1)
    p=[tl[(i,)]/3 for i in range(n)]
    print("n=%d M=%d s=%.2f r=%.6f (target %.6f) slice-violation=%.2e p=%s"%(n,M,s,f,(1-s)**M,pen,np.round(p,3)),flush=True)
