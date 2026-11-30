import numpy as np, torch, sys
from tkopt import search
from tklib import full_analysis, budget, triple_norm
n=int(sys.argv[1]); mode=sys.argv[2]; ns=int(sys.argv[3]); seed=int(sys.argv[4]); start=sys.argv[5] if len(sys.argv)>5 else 'rand'
gap=float(sys.argv[7]) if len(sys.argv)>7 else None
p0=None; eps=0.
if start=='sec1':
    from near1 import p0; eps=float(sys.argv[6])
out=search(n,mode,ns,seed,p0=p0,eps=eps,lams=(10.,1e3,1e5,1e7),iters=400,gap=gap)
for k,(rec,Xs,Ys,s) in enumerate(out):
    np.save(f"g{gap}_ob_{mode}_{n}_{seed}_{start}_{k}.npy",np.array([Xs,Ys,s],dtype=object),allow_pickle=True)
    R=full_analysis(s,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,verbose=False)
    bud,tsum,rows=budget(s,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,R['per'])
    tri=triple_norm(s,Xs[:,0],Ys[:,0],n)
    S=R['S']; SB=R['SB']
    print(f"RESULT gap={gap} s2/s1={s[1]/s[0]:.4f} {mode} n={n} seed={seed} {start} k={k} pen={rec['pen']:.1e} tri={tri/S:.1e} R={R['S1']/S:.5f} SB/S={SB/S:.5f} budget/S={bud/S:.5f} t/S={tsum/S:.5f} ThetaPQ/(2S)={R['thetaPQ']/(2*S):.5f} kappa_budget=SB/budget={SB/max(bud,1e-300):.3e} (SB+S/4-budget)/S={(SB+S/4-bud)/S:.4f}",flush=True)
    print("   edges (i,j,t_ij,tau_i->j,tau_j->i):",[(i,j,round(t,4),round(a,3),round(b,3)) for i,j,t,a,b in rows if t>1e-8])
