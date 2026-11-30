import numpy as np
from tkopt import search
from tklib import full_analysis
n=6
out=search(n,'rand',1,61,lams=(10.,1e3,1e5),iters=150)
for rec,Xs,Ys,s in out:
    np.save("rand6.npy",np.array([Xs,Ys,s],dtype=object),allow_pickle=True)
    R=full_analysis(s/s[0],Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,verbose=False); S=R['S']
    print(f"RESULT rand n=6 pen={rec['pen']:.1e} R={R['S1']/S:.4f} 2SB/S={2*R['SB']/S:.4f} -sumI/S={-R['sumq']/S:.4f} Theta/S={R['thetaPQ']/S:.4f} kappa={2*R['SB']/max(R['thetaPQ'],1e-300):.3e} (2SB+S/2-Th)/S={(2*R['SB']+S/2-R['thetaPQ'])/S:.4f} idD={R['idD']/S:.1e}",flush=True)
