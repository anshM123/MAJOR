"""Hill-climb for counterexample to min-multiplicativity (PSD X,Y): maximise bound - min_{SR2}<X(x)Y>."""
import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng
d=int(sys.argv[2]); its=int(sys.argv[3])
def srmin(X,dA,dB,r,starts): return -R.srnorm(-X,dA,dB,r,starts=starts)
def score(G,H,st=6):
    X=G@G.conj().T; Y=H@H.conj().T; X/=np.trace(X).real; Y/=np.trace(Y).real
    x1,x2=srmin(X,d,d,1,st),srmin(X,d,d,2,st); y1,y2=srmin(Y,d,d,1,st),srmin(Y,d,d,2,st)
    Z=np.kron(X,Y).reshape(d,d,d,d,d,d,d,d).transpose(0,2,1,3,4,6,5,7).reshape(d**4,d**4)
    bd=min(x2*y1,x1*y2); return (bd-srmin(Z,d*d,d*d,2,st))/max(bd,1e-3)
cg=lambda: rng.standard_normal((d*d,d*d))+1j*rng.standard_normal((d*d,d*d))
G,H=cg(),cg(); cur=score(G,H); step=0.5
for it in range(its):
    G2=G+step*cg(); H2=H+step*cg(); v=score(G2,H2)
    if v>cur: G,H,cur=G2,H2,v
    if it%25==0: print(it,cur,flush=True)
print("final",cur,"recheck",score(G,H,st=30))
