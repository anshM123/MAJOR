import numpy as np, torch, sys
from tkopt import search
from tklib import full_analysis, svd2
from sectors import sector_report
from examples import ehat
n=4
e=[ehat(n,i,0,np.eye(3)[1]) for i in range(n)]; h=[ehat(n,i,1,np.eye(3)[0]) for i in range(n)]
z=(e[0]+e[1])/np.sqrt(2); a=(e[2]+e[3])/np.sqrt(2); b=(h[2]+h[3])/np.sqrt(2); v=-(h[0]+h[1])/np.sqrt(2)
p0=torch.zeros(4,3**n,2); p0[0,:,0]=torch.tensor(z); p0[0,:,1]=torch.tensor(a); p0[2,:,0]=torch.tensor(b); p0[2,:,1]=torch.tensor(v)
if __name__=="__main__":
    for eps in [float(x) for x in sys.argv[1:]]:
        out=search(n,'rand',2,7,p0=p0,eps=eps,lams=(1e2,1e4,1e6,1e8),iters=500)
        for rec,Xs,Ys,s in out:
            R=full_analysis(s,Xs[:,0],Ys[:,0],Xs[:,1],Ys[:,1],n,verbose=False)
            taus=[np.round(r['PQ']['taus'],3).tolist() for r in R['per']]
            print(f"eps={eps} pen={rec['pen']:.1e} R={rec['R']:.5f} 2SB={2*R['SB']:.5f} -sumI={-R['sumq']:.5f} negPQ={R['negPQ']:.5f} ThetaPQ={R['thetaPQ']:.5f} negV={R['negV']:.5f} S={R['S']:.4f} | 2SB+S/2-Theta={2*R['SB']+R['S']/2-R['thetaPQ']:.4f}")
            print("   PQ taus per i:",taus)
