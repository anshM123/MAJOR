# Stormer Thm 6 test: is there a 2x2 compression (p⊗q) W^{⊗k} (p⊗q) of rank 1?  (W = I - ½Φ, d=3)
# If EP_k holds for all k, no such compression exists (psi non-CP).  Minimise sum of 3 smallest eigenvalues.
import numpy as np, sys
from scipy.optimize import minimize
d=3; k=int(sys.argv[1]); trials=int(sys.argv[2]); MODE=sys.argv[3] if len(sys.argv)>3 else "s3"; N=d**k
Om=np.zeros(d*d); 
for i in range(d): Om[i*d+i]=1
W1=np.eye(d*d)-0.5*np.outer(Om,Om)          # on (row_i, col_i)
# W^{⊗k} acting on vec C with index order (rows..., cols...): build via per-site
def Wk_apply(V):  # V shape (N,N) matrix C  -> returns matrix of W^{⊗k} vec C
    T=V.reshape((d,)*(2*k))
    for s in range(k):
        # contract site s: pair (row s, col s)
        T=np.moveaxis(T,[s,k+s],[0,1]); sh=T.shape
        T=(W1@T.reshape(d*d,-1)).reshape(sh); T=np.moveaxis(T,[0,1],[s,k+s])
    return T.reshape(N,N)
def orth(x):
    z=x[:2*N]+1j*x[2*N:]; Q,_=np.linalg.qr(z.reshape(N,2)); return Q
def f(x):
    A=orth(x[:4*N]); B=orth(x[4*N:])
    # basis C_ij = a_i b_j^T  (vec C ∈ rows⊗cols)
    Cs=[np.outer(A[:,i],B[:,j]) for i in range(2) for j in range(2)]
    WC=[Wk_apply(C) for C in Cs]
    M=np.array([[np.vdot(Cs[a],WC[b]) for b in range(4)] for a in range(4)])
    ev=np.linalg.eigvalsh((M+M.conj().T)/2)
    return (ev[1] if MODE=="l2" else ev[:3].sum()), ev
rng=np.random.default_rng(0); best=None
for t in range(trials):
    r=minimize(lambda x:f(x)[0], rng.standard_normal(8*N), method='L-BFGS-B',options={'maxiter':3000})
    v,ev=f(r.x); print(t, round(v,8), np.round(ev,6), flush=True)
    best=v if best is None else min(best,v)
print('k',k,'min sum of 3 smallest eigs',best)
