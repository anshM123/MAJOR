import numpy as np, torch, sys
from tkopt import search
from tklib import full_analysis
from near1 import p0, n
for delta in [0.02,0.05,0.1]:
    q=p0.clone(); q[0,:,0]*=(1+delta)
    out=search(n,'rand',2,11,p0=q,eps=1e-3,lams=(1e2,1e4,1e6,1e8),iters=500)
    for rec,Xs,Ys,s in out:
        R=full_analysis(s,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,verbose=False)
        thick=all(abs(t-3)<1e-6 for r in R['per'] for t in r['PQ']['taus'])
        print(f"delta={delta} pen={rec['pen']:.1e} s={np.round(s,4)} R={rec['R']:.5f} 2SB={2*R['SB']:.5f} -sumI={-R['sumq']:.5f} ThetaPQ={R['thetaPQ']:.5f} S={R['S']:.4f} allthick={thick} | kappa={2*R['SB']/R['thetaPQ']:.2e} 2SB+S/2-Theta={2*R['SB']+R['S']/2-R['thetaPQ']:.4f}",flush=True)
        np.save(f"near1b_{delta}_{len(out)}.npy",np.array([Xs,Ys,s],dtype=object),allow_pickle=True)
