import numpy as np, torch, sys
from tkopt import search
from tklib import full_analysis
n=int(sys.argv[1]); mode=sys.argv[2]; ns=int(sys.argv[3]); seed=int(sys.argv[4]); start=sys.argv[5] if len(sys.argv)>5 else 'rand'
gap=float(sys.argv[7]) if len(sys.argv)>7 else None
p0=None; eps=0.
if start=='sec1':
    from near1 import p0; eps=float(sys.argv[6])
out=search(n,mode,ns,seed,p0=p0,eps=eps,lams=(10.,1e3,1e5,1e7),iters=400,gap=gap)
for k,(rec,Xs,Ys,s) in enumerate(out):
    np.save(f"g{gap}_opt_{mode}_{n}_{seed}_{start}_{k}.npy",np.array([Xs,Ys,s],dtype=object),allow_pickle=True)
    R=full_analysis(s,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,verbose=False)
    thick=sum(abs(t-3)<1e-6 for r in R['per'] for t in r['PQ']['taus'])
    S=R['S']
    print(f"RESULT gap={gap} s2/s1={s[1]/s[0]:.4f} {mode} n={n} seed={seed} {start} k={k} pen={rec['pen']:.1e} R={R['S1']/S:.5f} 2SB/S={2*R['SB']/S:.5f} -sumI/S={-R['sumq']/S:.5f} ThetaPQ/S={R['thetaPQ']/S:.5f} negPQ/S={R['negPQ']/S:.5f} thicksites={thick}/{n*(n-1)} kappa={2*R['SB']/max(R['thetaPQ'],1e-300):.3e} (2SB+S/2-Theta)/S={(2*R['SB']+S/2-R['thetaPQ'])/S:.4f}",flush=True)
