# Hard cases: near-minimisers (r~0) and perturbations; all variants. usage: run_hard.py k nstart
import numpy as np, sys, json
from multiprocessing import Pool
from core import Ctx
k=int(sys.argv[1]); nst=int(sys.argv[2]); d=3; ctx=Ctx(d,k)
PAIR=len(sys.argv)>3 and sys.argv[3]=='pair'
MINS=np.load(f'data/min_k{k}_d{d}.npy')
def variants(C,rng):
    out={}
    out['strong_single']=ctx.best_comp(C,'single',False,False,nst,rng)[0]
    out['a_PeqQ']=ctx.best_comp(C,'single',True,False,nst,rng)[0]
    out['b_unit']=ctx.best_comp(C,'single',False,True,nst,rng)[0]
    if PAIR: out['d_pair']=ctx.best_comp(C,'pair',False,False,nst,rng)[0]
    out['adapted_only']=ctx.best_comp(C,'single',False,False,0,rng)[0]
    return out
def work(job):
    idx,eps,s=job
    rng=np.random.default_rng(1000*idx+s)
    C=MINS[idx].copy()
    if eps>0:
        # perturb the rank-2 FACTORS (keeps rank(C)=2); perturbing C itself would raise its rank
        U,s,Vh=np.linalg.svd(C); Fm=U[:,:2]*s[:2]; Am=Vh[:2].conj().T
        Z1=rng.standard_normal(Fm.shape)+1j*rng.standard_normal(Fm.shape)
        Z2=rng.standard_normal(Am.shape)+1j*rng.standard_normal(Am.shape)
        Fm=Fm+eps*np.linalg.norm(Fm)*Z1/np.linalg.norm(Z1); Am=Am+eps*np.linalg.norm(Am)*Z2/np.linalg.norm(Z2)
        C=Fm@Am.conj().T
        assert np.linalg.matrix_rank(C,tol=1e-9)==2
    C=C/np.linalg.norm(C)
    r=ctx.r(C)
    res=variants(C,rng)
    return dict(idx=idx,eps=eps,r=r,ranks=ctx.local_support_ranks(C),**res)
if __name__=='__main__':
    jobs=[(i,e,s) for i in range(len(MINS)) for e in [1e-3,1e-2,1e-1] for s in range(2)]
    out=[]
    with Pool(4) as p:
        for o in p.imap_unordered(work,jobs):
            out.append(o); print('done',len(out),'/',len(jobs),flush=True)
    json.dump(out,open(f'results/hard_eps_k{k}.json','w'),default=float)
    tol=1e-9
    print(f"k={k} nstart={nst}: {len(out)} cases")
    for e in [1e-3,1e-2,1e-1]:
        rows=[o for o in out if o['eps']==e]
        line=f" eps={e:g} r-range [{min(o['r'] for o in rows):.2e},{max(o['r'] for o in rows):.2e}] "
        for key in [kk for kk in ['strong_single','a_PeqQ','b_unit','d_pair','adapted_only'] if kk in rows[0]]:
            g=np.array([o[key]-o['r'] for o in rows])
            line+=f"| {key}: holds {np.mean(g<=tol):.2f} worst {g.max():.2e} "
        print(line)
    print(' full local rank 3 at all copies:', np.mean([all(x==(3,3) for x in o['ranks']) for o in out]))
