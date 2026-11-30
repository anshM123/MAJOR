"""max over the plane span{D(n,k1), D(n,k2)} of the anchor margin: v(theta) = cos theta D_k1 + sin theta D_k2 (phases removable by
the local torus diag(1,e^{i phi})^{(x)n}). Prints min over theta of top(defl)(T_v): > 1 means the whole plane is anchor-free."""
import numpy as np, sys, time
from schur_q import SymReduced
from core import dicke
n=int(sys.argv[1]); k1=int(sys.argv[2]); k2=int(sys.argv[3]); s=float(sys.argv[4]); M=int(sys.argv[5])
D1=dicke(n,k1,d=2); D1/=np.linalg.norm(D1); D2=dicke(n,k2,d=2); D2/=np.linalg.norm(D2)
res=[]
for th in np.linspace(0,np.pi,M,endpoint=False):
    v=np.cos(th)*D1+np.sin(th)*D2
    S=SymReduced(v,s,n); ev,evd=S.spectrum(); res.append((th,evd.max(),ev.min()))
res=np.array(res); i=res[:,1].argmin()
print(f"n={n} plane span(D{k1},D{k2}) s={s}: min_theta top(defl) = {res[i,1]:.5f} at theta={res[i,0]:.3f};  max = {res[:,1].max():.5f}; min_theta lam_min range [{res[:,2].min():.4f},{res[:,2].max():.4f}]",flush=True)
print("   ", " ".join(f"{t:.2f}:{x:.3f}" for t,x,_ in res),flush=True)
