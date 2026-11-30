# s=2/5: m(delta,n) = min q/|C|^2 over rank-2 C with dist^2(C/|C|, M_n) >= delta2  (M_n = cone of product minimisers)
# Danskin-type staged penalty: inner best product-operator per site (warm started), outer LBFGS with inner fixed.
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(2)
n=int(sys.argv[1]); d2s=[float(x) for x in sys.argv[2].split(',')]; nst=int(sys.argv[3]); s=0.4; D=3**n; mu=(1-2*s)*(1-s)**(n-1)
def Cof(p): return torch.complex(p[0],p[1])@torch.complex(p[2],p[3]).conj().T
def ov(Cn,i,V,A):
    Vc=torch.linalg.qr(V)[0]; P=Vc@Vc.conj().T; Y=Cn.reshape([3]*(2*n))
    for j in range(n):
        O=P if j==i else torch.outer(A[j]/torch.linalg.norm(A[j]),(A[j]/torch.linalg.norm(A[j])).conj())
        m=Y.dim()//2; Y=torch.tensordot(Y,O.conj(),dims=([0,m],[0,1]))
    return torch.abs(Y)**2/2
def inner(Cn,i,init=None,starts=2,g=None):
    best=(-1,None)
    inits=([init] if init is not None else [])+[None]*starts
    for ini in inits:
        if ini is None: V=torch.randn(3,2,dtype=CD,generator=g); A=[torch.randn(3,dtype=CD,generator=g) for _ in range(n)]
        else: V,A=ini[0].clone(),[a.clone() for a in ini[1]]
        V.requires_grad_(); [a.requires_grad_() for a in A]
        o=torch.optim.LBFGS([V]+A,max_iter=150,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
        def cl():
            o.zero_grad(); v=-ov(Cn,i,V,A); v.backward(); return v
        o.step(cl)
        with torch.no_grad(): v=ov(Cn,i,V,A).item()
        if v>best[0]: best=(v,(V.detach(),[a.detach() for a in A]))
    return best
res=[]
for d2 in d2s:
  for st in range(nst):
    t0=time.time(); g=torch.Generator().manual_seed(100*st+int(1000*d2))
    p=torch.randn(4,D,2,generator=g).requires_grad_(True)
    O=[None]*n
    lam=1e3
    for stage in range(25):
        with torch.no_grad(): Cn=Cof(p); Cn=Cn/torch.linalg.norm(Cn)
        ovs=[]
        for i in range(n):
            v,O[i]=inner(Cn,i,O[i],starts=(2 if stage%5==0 else 0),g=g); ovs.append(v)
        opt=torch.optim.LBFGS([p],max_iter=80,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-16)
        def cl():
            opt.zero_grad(); C=Cof(p); nr=torch.sum(C.real**2+C.imag**2); Cn=C/nr.sqrt()
            pen=sum(torch.relu(ov(Cn,i,O[i][0],O[i][1])-(1-d2))**2 for i in range(n))
            v=q(C,n,s)/nr+lam*pen; v.backward(); return v
        opt.step(cl); lam=min(lam*1.5,1e6)
    with torch.no_grad(): C=Cof(p); val=(q(C,n,s)/torch.sum(abs(C)**2)).item()
    dd=dist2_M(C,n,starts=4)
    T=C.reshape([3]*(2*n)); osr=[ (lambda sv:(sv[1]/sv[0]).item())(torch.linalg.svdvals(T.movedim((i,n+i),(0,1)).reshape(9,-1))) for i in range(n)]
    res.append((d2,val,dd,C,osr)); print('   op-Schmidt sv2/sv1 per site',np.round(osr,4).tolist(),' singular vals',np.round(torch.linalg.svdvals(C)[:3].numpy()/torch.linalg.norm(C).item(),4).tolist()); print(f'n={n} target d2>={d2}: q/|C|^2={val:.6f} mu={mu:.6f} slack={val-mu:.5f} slack/mu={(val-mu)/mu:.3f} verified d2={dd:.4f} ({time.time()-t0:.0f}s)',flush=True)
torch.save(res,f'sd_n{n}.pt')
