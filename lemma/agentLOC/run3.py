import numpy as np, sys, time
from loclib import *
def sector_weights(pt, v):
    """norm^2 of Cdot(v) in qubit block, ran-leak, coran-leak"""
    Cd=pt.Cdot(v[None])[0]; dg=pt.digits
    rq=np.all(dg<2,axis=1); 
    q=np.sum(abs(Cd[np.ix_(rq,rq)])**2); x=np.sum(abs(Cd[~rq])**2); y=np.sum(abs(Cd[:,~rq])**2)
    return q,x,y
def zero_modes(pt, tolz=1e-7):
    S=span_coords(pt,pt.sym_dirs())
    w,V=np.linalg.eigh(pt.G); Gi=V@np.diag(w**-0.5)@V.T
    Hn=Gi@pt.H@Gi; ev,EV=np.linalg.eigh(Hn)
    Z=Gi@EV[:,np.abs(ev)<tolz]          # zero modes in K coords
    # remove sym span (G-orthogonal complement within Z)
    Sn=np.linalg.inv(Gi)@S; Zn=np.linalg.inv(Gi)@Z
    Us,ss,_=np.linalg.svd(Sn,full_matrices=False); Us=Us[:,ss>1e-8*ss[0]]
    Zr=Zn-Us@(Us.T@Zn); u,s,_=np.linalg.svd(Zr,full_matrices=False)
    Zc=Gi@u[:,s>1e-6]
    return ev, Z, Zc, Us.shape[1]
if __name__=='__main__':
    n=int(sys.argv[1]); seed=int(sys.argv[2]) if len(sys.argv)>2 else 0
    rng=np.random.default_rng(seed)
    Q=np.linalg.qr(rng.standard_normal((n,2)))[0]
    X0,Y0=onex(Q[:,0],Q[:,1])
    t=time.time(); pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
    print('n',n,'rank A',pt.rank,'k',pt.k,'gnorm',pt.gnorm,'time',time.time()-t,flush=True)
    ev,Z,Zc,rs=zero_modes(pt)
    print('min eig',ev[:3],'#zero',Z.shape[1],'sym rank',rs,'non-sym zero',Zc.shape[1])
    pos=ev[ev>1e-7]; print('smallest positive', np.round(pos[:8],5))
    for j in range(Zc.shape[1]):
        print('  zero mode',j,'(q,x,y) =',np.round(sector_weights(pt,pt.K@Zc[:,j]),4))
