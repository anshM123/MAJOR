"""Single-site PSD lemma: for t in [0,1/3] and PSD Y on 3x3 (pair space 9x9):
   m2(W_t (x) Y) >= min((1-2t) m1(Y), (1-t) m2(Y)).   Hill-climb over Y to find a violation."""
import numpy as np, sys, r4_mult as R
rng=np.random.default_rng(int(sys.argv[1])); R.rng=rng
def srmin(X,dA,dB,r,starts): return -R.srnorm(-X,dA,dB,r,starts=starts)
om=np.eye(3).reshape(-1)/np.sqrt(3)
def score(G,t,st=6):
    Y=G@G.conj().T; Y/=np.trace(Y).real
    W=np.eye(9)-3*t*np.outer(om,om)
    y1,y2=srmin(Y,3,3,1,st),srmin(Y,3,3,2,st)
    Z=np.kron(W,Y).reshape(3,3,3,3,3,3,3,3).transpose(0,2,1,3,4,6,5,7).reshape(81,81)
    bd=min((1-2*t)*y1,(1-t)*y2); return bd-srmin(Z,9,9,2,st)
its=int(sys.argv[2]); t=float(sys.argv[3])
cg=lambda: rng.standard_normal((9,9))*rng.uniform(0,1,(1,9))**3+1j*rng.standard_normal((9,9))*rng.uniform(0,1,(1,9))**3
G=cg(); cur=score(G,t)
for it in range(its):
    G2=G+0.4*cg(); v=score(G2,t)
    if v>cur: G,cur=G2,v
    if it%20==0: print(it,cur,flush=True)
print("final",cur,"recheck(30 starts)",score(G,t,st=30))
