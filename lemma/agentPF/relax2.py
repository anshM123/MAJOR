# Relaxation of pencil-FO1 (see relax.py) + "descent" constraints: a valid rank-2 inequality on m sites (EP_m, m<=3; BGH at m=2)
# tensored with a separable sector-diagonal W = prod (I+(w-1)Pi), w in {0,4}, on the other n-m sites, gives
#   sum_T prod_{i in T\R} w_i * f(|T cap R|) * M_T  >= 0   (PSD on the 4-dim logical space; no partial transpose).
# Symmetrised over S_n.  Full 4x4 logical matrices kept (torus-twirl block form).
import cvxpy as cp, numpy as np, sys, itertools
from math import comb
FUN={'EP1':[1,-.5],'EP2':[1,-.5,.25],'EP3':[1,-.5,.25,-.125],'BGH':[2,-.5,.25]}  # f(r): coefficient per sector with r clicks in R
# BGH: 2w0 - w1 - w2 + w12/2 >=0  -> per-sector: r=0:2, r=1:-1/2 each?  careful: w1,w2 are single sectors -> coefficient -1 each.
FUN['BGH']=[2,-1,.5]
def ek(n,j,k):
    return sum(comb(j,i)*comb(n-j,k-i)*4**i*(-2)**(k-i) for i in range(max(0,k-(n-j)),min(j,k)+1))/comb(n,k)
def descent_coef(n,m,j,f,k):
    # sites: R (m), S4 (j sites w=4), S0 (n-m-j sites w=0). coefficient sum over |T|=k, divided by C(n,k)
    tot=0
    for r in range(0,min(m,k)+1):
        q=k-r
        if q<0 or q>j: continue
        tot+=comb(m,r)*comb(j,q)*4**q*f[r]
    return tot/comb(n,k)
def build(n,rho,H1max,descents=(),b1min=None):
    s1,s2=1/np.sqrt(1+rho**2),rho/np.sqrt(1+rho**2); u=np.array([s2,-s1]); U=np.outer(u,u)
    A0=cp.Variable((2,2),hermitian=True); A1=cp.Variable((2,2),hermitian=True)
    mu=cp.Variable(n+1,nonneg=True); c=cp.Variable(n+1,nonneg=True); d=cp.Variable(n+1,nonneg=True)
    A=[A0,A1]+[mu[k]*U for k in range(2,n+1)]
    cons=[A0>>0,A1>>0,mu[0]==0,mu[1]==0,sum(A)==np.eye(2),cp.sum(c)==1,cp.sum(d)==1]
    def lin(e):
        return sum(e[k]*A[k] for k in range(n+1)), e@c, e@d
    for j in range(n+1):
        TA,Tc,Td=lin(np.array([ek(n,j,k) for k in range(n+1)]))
        cons+=[cp.real(TA[0,0])>=0,cp.real(TA[1,1])>=0,
               cp.bmat([[cp.reshape(Tc,(1,1),order='C'),cp.reshape(TA[0,1],(1,1),order='C')],[cp.reshape(cp.conj(TA[0,1]),(1,1),order='C'),cp.reshape(Td,(1,1),order='C')]])>>0]
    for name in descents:
        f=FUN[name]; m=len(f)-1
        if m>n: continue
        for j in range(n-m+1):
            TA,Tc,Td=lin(np.array([descent_coef(n,m,j,f,k) for k in range(n+1)]))
            cons+=[TA>>0,Tc>=0,Td>=0]   # plain PSD of the block-diagonal 4x4
    H1=u[0]**2*sum((1-(-2)**k)*mu[k] for k in range(2,n+1))
    if H1max is not None: cons.append(H1<=H1max)
    S=1.0
    b1=(2*(s1**2*cp.real(A1[0,0])+s1**2*c[1]+s2**2*d[1]+s2**2*cp.real(A1[1,1]))-cp.real(np.array([s1,s2])@A1@np.array([s1,s2])))/3
    if b1min is not None: cons.append(b1>=b1min)
    return A1,cons,dict(A0=A0,A1=A1,mu=mu,c=c,d=d,b1=b1)
def solve(n,rho,H1max,psi,descents=(),b1min=None,ret=False):
    A1,cons,V=build(n,rho,H1max,descents,b1min)
    pr=cp.Problem(cp.Maximize(cp.real(np.conj(psi)@A1@psi)),cons)
    try: pr.solve(solver='CLARABEL')
    except Exception: pr.solve(solver='SCS',eps=1e-9)
    if ret: return pr.value,{k:v.value for k,v in V.items()}
    return pr.value
def best(n,rho,H1max,descents=(),b1min=None,ng=9):
    bv=-1;barg=None
    for th in np.linspace(0,np.pi/2,ng):
        for ph in np.linspace(0,np.pi,ng):
            psi=np.array([np.cos(th),np.exp(1j*ph)*np.sin(th)])
            v=solve(n,rho,H1max,psi,descents,b1min)
            if v is not None and v>bv: bv,barg=v,(round(th,3),round(ph,3))
    return bv,barg
if __name__=='__main__':
    n=int(sys.argv[1]); rho=float(sys.argv[2]); H=None if sys.argv[3]=='none' else float(sys.argv[3])
    ds=tuple(sys.argv[4].split(',')) if len(sys.argv)>4 and sys.argv[4]!='-' else ()
    print(n,rho,H,ds,best(n,rho,H,ds))
