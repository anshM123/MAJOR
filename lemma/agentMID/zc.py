# census of zeros of q_{n,1/2} on rank-2: random-start minimisation, classify
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
n=int(sys.argv[1]); ns=int(sys.argv[2]); s=float(sys.argv[3]) if len(sys.argv)>3 else .5; seed=int(sys.argv[4]) if len(sys.argv)>4 else 0
torch.manual_seed(seed); D=3**n
def Cof(p): X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3]); return X@Y.conj().T
def opschmidt(C,n,i):
    T=C.reshape([3]*(2*n)).movedim((i,n+i),(0,1)).reshape(9,-1); sv=torch.linalg.svdvals(T); return sv/sv[0]
out=[]
for k in range(ns):
    p=torch.randn(4,D,2).requires_grad_(True)
    opt=torch.optim.LBFGS([p],max_iter=4000,line_search_fn='strong_wolfe',tolerance_grad=1e-14,tolerance_change=1e-18,history_size=50)
    def cl():
        opt.zero_grad(); C=Cof(p); v=q(C,n,s)/torch.sum(abs(C)**2); v.backward(); return v
    for _ in range(3): opt.step(cl)
    with torch.no_grad():
        C=Cof(p); C=C/torch.linalg.norm(C); val=q(C,n,s).item()
        js=joint_support(C,n); lam3=[j[0] for j in js]
        osr=[opschmidt(C,n,i)[1].item() for i in range(n)]
        X,Y,sv=frames(C)
        lr=[torch.linalg.eigvalsh(rho1(X,n,i))[0].item() for i in range(n)]; lc=[torch.linalg.eigvalsh(rho1(Y,n,i))[0].item() for i in range(n)]
        Sk=S_k(C,n)
        if max(lam3)<1e-6: cls='LUqubit'
        elif min(osr)<1e-4: cls='P(x)D site %d'%int(np.argmin(osr))
        else: cls='OTHER'
    out.append(dict(C=C,val=val,lam3=lam3,osr=osr,cls=cls,sv=sv,Sk=Sk))
    print(f'n={n} s={s} run {k}: q/|C|^2={val:.3e} sv2/sv1={(sv[1]/sv[0]).item():.3f} cls={cls} maxlam3={max(lam3):.1e} min opSchmidt2={min(osr):.1e} S1={Sk[0]:.3f} S2={Sk[1]:.2e}',flush=True)
torch.save(out,f'zc_n{n}_s{s}_{seed}.pt')
