"""Cutting-plane search for a gauge s making M_g(phi) >= 0 (block positivity) for MON (or T1)."""
import sys; sys.path.insert(0,'.')
from olib import *
from scipy.optimize import linprog
def randvec(O,rng):
    v=rng.standard_normal(O.D)+1j*rng.standard_normal(O.D); return v/np.linalg.norm(v)
def randprod(O,rng):
    v=np.ones(1)
    for dd in O.dims:
        x=rng.standard_normal(dd)+1j*rng.standard_normal(dd); v=np.kron(v,x/np.linalg.norm(x))
    return v
def run(n,d,w=wMON,rounds=40,starts=12,seed=0,box=200.,verbose=True):
    rng=np.random.default_rng(seed); O=Op(n,d); et=eta(n,d,w)
    cuts=[]; s=np.zeros(n+1); pts=[]
    def row(F):
        # B = sum_m (eta(m)-s(m))F[m,0] + s(n-m)F[m,1] = const + a.s
        const=sum(float(et[m])*F[m,0] for m in range(n+1)); a=np.zeros(n+1)
        for m in range(n+1): a[m]-=F[m,0]; a[n-m]+=F[m,1]
        return const,a
    tau=None
    for r in range(rounds):
        g=gfun(n,et,s); res=[]
        st=[None]*starts+[p for p in pts[-6:]]+[randprod(O,rng) for _ in range(starts)]+[p+0.3*randvec(O,rng) for p in pts[-6:]]
        st=[x/np.linalg.norm(x) if x is not None else None for x in st]
        for x in st:
            v,phi,chi=O.seesaw(g,rng,start=x); res.append((v,phi,chi))
        res.sort(key=lambda z:z[0]); vmin=res[0][0]
        if verbose: print(f'round {r} tau_LP={tau} oracle min={vmin:.3e} s={np.round(s,4)}',flush=True)
        if vmin>-1e-9 and r>0: break
        for v,phi,chi in res[:4]:
            cuts.append(row(O.fvec(phi,chi))); pts.append(phi)
        # LP: max tau s.t. const+a.s >= tau
        A=[];b=[]
        for c,a in cuts: A.append(np.r_[-a,1.]); b.append(c)
        sol=linprog(np.r_[np.zeros(n+1),-1.],A_ub=np.array(A),b_ub=np.array(b),bounds=[(-box,box)]*(n+1)+[(None,0)],method='highs')
        s=sol.x[:n+1]; tau=sol.x[-1]
    return s,tau,vmin
if __name__=='__main__':
    n,d=int(sys.argv[1]),int(sys.argv[2]); w=wMON if len(sys.argv)<4 or sys.argv[3]=='MON' else wT1
    s,tau,v=run(n,d,w)
    print('FINAL',n,d,'s=',s,'tau=',tau,'oracle',v)
