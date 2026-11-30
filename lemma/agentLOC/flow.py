"""Is a Hessian zero mode tangent to the equality set?  Start at C0 + t*Cdot(v) (exactly rank 2),
minimise f + penalty*slice on V by LBFGS; report distance moved / t  (-> 0 iff v tangent to E)."""
import numpy as np, torch, sys, itertools
from loclib import *
from points import *
from run3 import zero_modes
torch.set_default_dtype(torch.float64)
def torch_f(X,Y,n):
    C=X@Y.conj().T; T=C.reshape((3,)*(2*n)); S=torch.sum(torch.abs(C)**2)
    S1=0; pen=0
    for i in range(n):
        S1=S1+torch.sum(torch.abs(torch.diagonal(T,dim1=i,dim2=i+n).sum(-1))**2)
    for i,j in itertools.combinations(range(n),2):
        t=torch.diagonal(torch.diagonal(T,dim1=j,dim2=j+n).sum(-1),dim1=i,dim2=i+n-1).sum(-1)
        pen=pen+torch.sum(torch.abs(t)**2)
    return 2*S-S1,pen,C
def descend(X,Y,n,iters=400):
    p=torch.tensor(np.stack([X.real,X.imag,Y.real,Y.imag]),requires_grad=True)
    for lam in [1e4,1e6,1e8]:
        opt=torch.optim.LBFGS([p],max_iter=iters,line_search_fn='strong_wolfe',tolerance_grad=1e-15,tolerance_change=1e-18)
        def cl():
            opt.zero_grad(); f,pen,C=torch_f(torch.complex(p[0],p[1]),torch.complex(p[2],p[3]),n); l=f+lam*pen; l.backward(); return l
        opt.step(cl)
    with torch.no_grad():
        f,pen,C=torch_f(torch.complex(p[0],p[1]),torch.complex(p[2],p[3]),n)
    return C.numpy(),float(f),float(pen)
mode=sys.argv[1]; n=int(sys.argv[2])
C=prodvec_point(n) if mode=='pv' else (padded2_point(n) if mode=='pad2' else (spectator_point() if mode=='spec' else None))
if mode=='onex':
    rng=np.random.default_rng(0); Q=np.linalg.qr(rng.standard_normal((n,2)))[0]; X0,Y0=onex(Q[:,0],Q[:,1]); C=X0@Y0.conj().T
X0,Y0=to_XY(C); pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
ev,Z,Zc,rs=zero_modes(pt)
w,V=np.linalg.eigh(pt.G); Gi=V@np.diag(w**-0.5)@V.T; evs,EV=np.linalg.eigh(Gi@pt.H@Gi)
rng=np.random.default_rng(1)
tests=[('zero-mode combo',Zc@rng.standard_normal(Zc.shape[1])) for _ in range(4)]
tests+=[('zero-mode single %d'%j,Zc[:,j]) for j in range(0,Zc.shape[1],max(1,Zc.shape[1]//4))]
tests+=[('positive mode ev=%.3f'%evs[j],Gi@EV[:,j]) for j in [np.where(evs>1e-6)[0][0]]]
for name,c in tests:
    v=pt.K@c; Cd=pt.Cdot(v[None])[0]; v=v/np.linalg.norm(Cd)
    out=[]
    for t in [0.04,0.01]:
        Xd,Yd=pt.XY(v[None]); X=pt.X0+t*Xd[0]; Y=pt.Y0+t*Yd[0]
        Cs=X@Y.conj().T; Cm,f,pen=descend(X,Y,n)
        out.append((t,np.linalg.norm(Cm-Cs)/t,f,pen))
    print(name, ' '.join(f't={t}: d/t={d:.3e} f={f:.1e} pen={pe:.0e}' for t,d,f,pe in out),flush=True)
