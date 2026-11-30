"""re-evaluate saved points with tolerant supports (relative singular-value cut tol)."""
import numpy as np, sys, tklib
from tklib import full_analysis, budget
tols=[1e-9,1e-6,1e-4,1e-3,1e-2]
orig=tklib.rng_proj
for fn in sys.argv[1:]:
    Xs,Ys,s=np.load(fn,allow_pickle=True); n=int(round(np.log(Xs.shape[0])/np.log(3))); sc=s/s[0]
    out=[]
    for tol in tols:
        tklib.rng_proj=lambda M,t=None,tol=tol: orig(M,tol)
        R=full_analysis(sc,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,verbose=False)
        bud,ts,_=budget(sc,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,R['per'])
        S=R['S']
        out.append(f"tol={tol:.0e}: (2SB+S/2-Th)/S={(2*R['SB']+S/2-R['thetaPQ'])/S:+.4f} (SB+S/4-bud)/S={(R['SB']+S/4-bud)/S:+.4f} (2SB-Th)/S={(2*R['SB']-R['thetaPQ'])/S:+.4f}")
    tklib.rng_proj=orig
    print(fn,"s2/s1=%.3f"%(s[1]/s[0])); [print("   ",o) for o in out]
