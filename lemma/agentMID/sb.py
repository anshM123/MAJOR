# s=2/5: m_B(r2,n) = min q/|C|^2 over rank-2 C with Segre distance^2 of BOTH ran C and ran C* >= r2 (product-free planes)
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(2)
n=int(sys.argv[1]); r2s=[float(x) for x in sys.argv[2].split(',')]; nst=int(sys.argv[3]); s=0.4; D=3**n; mu=(1-2*s)*(1-s)**(n-1)
def XY(p): return torch.complex(p[0],p[1]),torch.complex(p[2],p[3])
def prodv(A):
    v=A[0]/torch.linalg.norm(A[0])
    for a in A[1:]: v=torch.kron(v,a/torch.linalg.norm(a))
    return v
def ovp(Q,A): return torch.sum(abs(Q.conj().T@prodv(A))**2)
def inner(Q,init,starts,g):
    best=(-1,None)
    for ini in ([init] if init is not None else [])+[None]*starts:
        A=[torch.randn(3,dtype=CD,generator=g) for _ in range(n)] if ini is None else [a.clone() for a in ini]
        [a.requires_grad_() for a in A]
        o=torch.optim.LBFGS(A,max_iter=150,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def cl():
            o.zero_grad(); v=-ovp(Q,A); v.backward(); return v
        o.step(cl)
        with torch.no_grad(): v=ovp(Q,A).item()
        if v>best[0]: best=(v,[a.detach() for a in A])
    return best
for r2 in r2s:
  for st in range(nst):
    t0=time.time(); g=torch.Generator().manual_seed(7+100*st+int(1000*r2))
    p=torch.randn(4,D,2,generator=g).requires_grad_(True); Ax=None; Ay=None; lam=1e3
    for stage in range(25):
        with torch.no_grad():
            X,Y=XY(p); Qx=torch.linalg.qr(X)[0]; Qy=torch.linalg.qr(Y)[0]
        sts=3 if stage%5==0 else 0
        vx,Ax=inner(Qx,Ax,sts,g); vy,Ay=inner(Qy,Ay,sts,g)
        opt=torch.optim.LBFGS([p],max_iter=80,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-16)
        def cl():
            opt.zero_grad(); X,Y=XY(p); C=X@Y.conj().T; nr=torch.sum(C.real**2+C.imag**2)
            Qx=torch.linalg.qr(X)[0]; Qy=torch.linalg.qr(Y)[0]
            pen=torch.relu(ovp(Qx,Ax)-(1-r2))**2+torch.relu(ovp(Qy,Ay)-(1-r2))**2
            v=q(C,n,s)/nr+lam*pen; v.backward(); return v
        opt.step(cl); lam=min(lam*1.5,1e6)
    with torch.no_grad():
        X,Y=XY(p); C=X@Y.conj().T; val=(q(C,n,s)/torch.sum(abs(C)**2)).item(); Qx=torch.linalg.qr(X)[0]; Qy=torch.linalg.qr(Y)[0]
    dx=prod_dist2([Qx[:,0],Qx[:,1]],n,starts=8,iters=300); dy=prod_dist2([Qy[:,0],Qy[:,1]],n,starts=8,iters=300)
    T=C.reshape([3]*(2*n)); osr=[(lambda sv:(sv[1]/sv[0]).item())(torch.linalg.svdvals(T.movedim((i,n+i),(0,1)).reshape(9,-1))) for i in range(n)]
    d2M=dist2_M(C,n,starts=3)
    print(f'n={n} r2>={r2}: q/|C|^2={val:.6f} ratio/mu={val/mu:.4f} verified d2(ran)={dx:.4f} d2(coran)={dy:.4f} d2_M={d2M:.3f} opSchmidt={np.round(osr,3).tolist()} ({time.time()-t0:.0f}s)',flush=True)
    torch.save(C,f'sb_n{n}_{r2}_{st}.pt')
