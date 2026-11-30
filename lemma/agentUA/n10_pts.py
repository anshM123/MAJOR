import numpy as np, time
from schur_q import SymReduced
from core import dicke
n=10
fams={'Dhalf':dicke(n,5,d=2),'D2':dicke(n,2,d=2),'W':dicke(n,1,d=2)}
g=np.zeros(2**n); g[0]=g[-1]=1; fams['GHZ2']=g
pts={'Dhalf':(0.37,0.38),'D2':(0.42,0.43),'W':(0.444,0.487),'GHZ2':(0.425,0.432)}
for name,ss in pts.items():
    for s in ss:
        t=time.time(); S=SymReduced(fams[name],s,n); ev,evd=S.spectrum()
        print(f"n=10 {name} s={s}: min {ev.min():.5f} top(defl) {evd.max():.5f} [{time.time()-t:.0f}s]",flush=True)
