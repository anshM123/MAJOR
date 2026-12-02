"""Cutting-plane search for gauge s making the GS_n operator block-positive.  Target eta (by |R|, R subset of sites):
   GS_n = sum_{i<j} [f(ijL) - f(iL) - f(jL) + f(L)],  f(QL) = f([n]\\Q)."""
import sys; sys.path.insert(0,'.')
from olib import *
from cutlp import randvec, randprod
from scipy.optimize import linprog
def eta_gs(n):
    e=[0.0]*(n+1); e[n-2]=1.0; e[n-1]=-(n-1.0); e[n]=math.comb(n,2)*1.0; return e
def run(n,d,box=10.,rounds=60,starts=10,seed=0,obj=None):
    rng=np.random.default_rng(seed); O=Op(n,d); et=eta_gs(n)
    cuts=[]; pts=[]; s=np.zeros(n+1); tau=None
    def row(F):
        const=sum(et[m]*F[m,0] for m in range(n+1)); a=np.zeros(n+1)
        for m in range(n+1): a[m]-=F[m,0]; a[n-m]+=F[m,1]
        return const,a
    for r in range(rounds):
        g=gfun(n,et,s); res=[]
        st=[None]*starts+[randprod(O,rng) for _ in range(starts)]+pts[-8:]+[(p+0.2*randvec(O,rng)) for p in pts[-8:]]
        for x in st:
            if x is not None: x=x/np.linalg.norm(x)
            res.append(O.seesaw(g,rng,start=x))
        res.sort(key=lambda z:z[0]); vmin=res[0][0]
        print(f'round {r} tau={tau} oracle={vmin:.3e} s={np.round(s,4)}',flush=True)
        if vmin>-1e-9 and r>0: break
        for v,phi,chi in res[:5]: cuts.append(row(O.fvec(phi,chi))); pts.append(phi)
        A=[np.r_[-a,1.] for c,a in cuts]; b=[c for c,a in cuts]
        c=np.r_[np.zeros(n+1),-1.]
        sol=linprog(c,A_ub=np.array(A),b_ub=np.array(b),bounds=[(0,0)]+[(-box,box)]*n+[(None,0)],method='highs')
        s=sol.x[:n+1]; tau=sol.x[-1]
        if tau>-1e-10:  # among feasible, minimise |s|_1 to get a 'small' gauge
            A2=np.c_[np.array([-a for c,a in cuts]),np.zeros((len(cuts),n+1))]
            # min sum t, -t<=s<=t, cuts: const + a.s >= 0
            Aub=np.r_[np.c_[np.array([-a for c,a in cuts]),np.zeros((len(cuts),n+1))],
                      np.c_[np.eye(n+1),-np.eye(n+1)],np.c_[-np.eye(n+1),-np.eye(n+1)]]
            bub=np.r_[np.array([c for c,a in cuts]),np.zeros(2*(n+1))]
            sol2=linprog(np.r_[np.zeros(n+1),np.ones(n+1)],A_ub=Aub,b_ub=bub,bounds=[(0,0)]+[(-box,box)]*n+[(0,None)]*(n+1),method='highs')
            if sol2.status==0: s=sol2.x[:n+1]
    return s,tau,vmin
if __name__=='__main__':
    n,d=int(sys.argv[1]),int(sys.argv[2]); box=float(sys.argv[3]) if len(sys.argv)>3 else 10.
    s,tau,v=run(n,d,box)
    print('FINAL n,d',n,d,'s',np.round(s,6),'tau',tau,'oracle',v)
    print('g(m,0),g(m,1):'); print(gfun(n,eta_gs(n),s))
