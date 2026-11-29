"""Hill-climb for a counterexample to SR-2 multiplicativity (d x d local blocks, X,Y PSD of rank r)."""
import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng
d=int(sys.argv[2]); r=int(sys.argv[3]); its=int(sys.argv[4])
def ratio(G,H,st=8):
    X=G@G.conj().T; Y=H@H.conj().T; X/=np.trace(X).real; Y/=np.trace(Y).real
    x1,x2=R.srnorm(X,d,d,1,starts=st),R.srnorm(X,d,d,2,starts=st); y1,y2=R.srnorm(Y,d,d,1,starts=st),R.srnorm(Y,d,d,2,starts=st)
    Z=np.kron(X,Y).reshape(d,d,d,d,d,d,d,d).transpose(0,2,1,3,4,6,5,7).reshape(d**4,d**4)
    return R.srnorm(Z,d*d,d*d,2,starts=st)/max(x2*y1,x1*y2)
cg=lambda: rng.standard_normal((d*d,r))+1j*rng.standard_normal((d*d,r))
G,H=cg(),cg(); cur=ratio(G,H); step=0.3
for it in range(its):
    G2=G+step*cg(); H2=H+step*cg(); v=ratio(G2,H2)
    if v>cur: G,H,cur=G2,H2,v
    if it%20==0: print(it,cur,flush=True)
print("final",cur, "recheck", ratio(G,H,st=40))
np.save(f"r4d_{sys.argv[1]}.npy",np.array([G,H]))
