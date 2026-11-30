"""for (near-)degenerate s1~s2 points: scan U(2) rotations of the SVD frame; report min/max of the
s=2/5 charge margin (2SB+S/2-Theta)/S and of (SB+S/4-budget)/S. (phases irrelevant: SU(2)/U(1) params th,ph)"""
import numpy as np, sys
from tklib import full_analysis, budget
for fn in sys.argv[1:]:
    Xs,Ys,s=np.load(fn,allow_pickle=True); n=int(round(np.log(Xs.shape[0])/np.log(3)))
    sb=np.sqrt((s[0]**2+s[1]**2)/2); sc=1/sb
    res=[]
    for th in np.linspace(0,np.pi/2,7):
        for ph in np.linspace(0,np.pi,4,endpoint=False):
            U=np.array([[np.cos(th),-np.exp(-1j*ph)*np.sin(th)],[np.exp(1j*ph)*np.sin(th),np.cos(th)]])
            X=Xs@U; Y=Ys@U
            ss=np.array([1.,1.])  # normalised
            R=full_analysis(ss,X[:,0],Y[:,0],X[:,1],Y[:,1],n,verbose=False)
            bud,ts,_=budget(ss,X[:,0],Y[:,0],X[:,1],Y[:,1],n,R['per'])
            S=2.
            res.append((th,ph,(2*R['SB']+S/2-R['thetaPQ'])/S,(R['SB']+S/4-bud)/S,ts,R['SB']))
            if th==0: break
    a=np.array([r[2:] for r in res])
    i=np.argmax(a[:,0]); j=np.argmax(a[:,1])
    print(fn,f"gap s2/s1={s[1]/s[0]:.6f}; over rotations: charge margin in [{a[:,0].min():.4f},{a[:,0].max():.4f}] (best at th={res[i][0]:.2f},t={a[i,2]:.3f}); budget margin in [{a[:,1].min():.4f},{a[:,1].max():.4f}]; t range [{a[:,2].min():.3f},{a[:,2].max():.3f}] SB max {a[:,3].max():.1e}",flush=True)
