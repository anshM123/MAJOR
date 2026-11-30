import numpy as np
from examples import ehat, word, run
n=4
e=[ehat(n,i,0,np.eye(3)[1]) for i in range(n)]; h=[ehat(n,i,1,np.eye(3)[0]) for i in range(n)]
u=np.ones(4)/2; w=np.array([1,2,3,-6])/np.sqrt(50)
ue=sum(u[i]*e[i] for i in range(4)); we=sum(w[i]*e[i] for i in range(4))
uh=sum(u[i]*h[i] for i in range(4)); wh=sum(w[i]*h[i] for i in range(4))
g=word([2,2,2,2]); f=(word([2,1,1,1])+word([1,2,1,1])+word([1,1,2,1])+word([1,1,1,2]))/2
res=[]
for lam,mu in [(0,0),(0.25,0.25),(0.5,0.5),(1,1),(1,0),(0,1),(2,2),(3,0.5),(0.5,3),(5,5)]:
    R=run(ue+lam*g,wh+mu*f,-we,uh,n,f"K4 lam={lam} mu={mu}")
    res.append((lam,mu,R['S'],R['S1'],R['SB'],R['sumq'],R['negPQ'],R['negV'],R['thetaPQ']))
print("lam mu | S S1/S 2SB -sumq negPQ negV Theta | kappa=2SB/Theta  s=2/5 margin 2SB+S/2-Theta")
for r in res:
    lam,mu,S,S1,SB,Q,nP,nV,Th=r
    print(f"{lam} {mu} | {S:.4f} {S1/S:.4f} {2*SB:.4f} {-Q:.4f} {nP:.4f} {nV:.4f} {Th:.4f} | {2*SB/Th if Th>0 else np.inf:.4f} {2*SB+S/2-Th:.4f}")
