# s=2/5: random-start minimisation of q/|C|^2 over rank-2; is every (local) minimiser in M_n?
import sys,time; sys.path.insert(0,'/home/user/MAJOR/lemma/agentMID'); from midlib import *
torch.set_num_threads(4)
n=int(sys.argv[1]); ns=int(sys.argv[2]); seed=int(sys.argv[3]); s=0.4; D=3**n; mu=0.2*0.6**(n-1)
torch.manual_seed(seed)
def Cof(p): X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3]); return X@Y.conj().T
out=[]
for k in range(ns):
    t0=time.time(); p=torch.randn(4,D,2).requires_grad_(True)
    opt=torch.optim.LBFGS([p],max_iter=3000,line_search_fn='strong_wolfe',tolerance_grad=1e-13,tolerance_change=1e-17,history_size=50)
    def cl():
        opt.zero_grad(); C=Cof(p); v=q(C,n,s)/torch.sum(abs(C)**2); v.backward(); return v
    for _ in range(2): opt.step(cl)
    with torch.no_grad():
        C=Cof(p); v=(q(C,n,s)/torch.sum(abs(C)**2)).item()
    d2=dist2_M(C,n,starts=2)
    out.append((v,d2)); print(f'n={n} run {k}: q/|C|^2={v:.8f} (mu={mu:.8f}, slack {v-mu:.1e}) dist2_M={d2:.1e} ({time.time()-t0:.0f}s)',flush=True)
torch.save(out,f'm4_n{n}_{seed}.pt')
