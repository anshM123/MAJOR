# independent falsification test of M_k: min over rank-2 C of q_k(t,C)/||C||^2 vs (1-2t)(1-t)^(k-1)
import numpy as np, itertools, sys
from scipy.optimize import minimize
d=int(sys.argv[1]); k=int(sys.argv[2]); t=float(sys.argv[3]); trials=int(sys.argv[4]); seed=int(sys.argv[5]) if len(sys.argv)>5 else 0
N=d**k; L='abcdefgh'; R='ABCDEFGH'
subs=[J for r in range(k+1) for J in itertools.combinations(range(k),r)]
def ein(J):
    rows=list(L[:k]); cols=list(R[:k])
    for s in J: cols[s]=rows[s]
    inp=''.join(rows)+''.join(cols)
    out=''.join(rows[s] for s in range(k) if s not in J)+''.join(cols[s] for s in range(k) if s not in J)
    return inp+'->'+out
E={J:ein(J) for J in subs}
def qgrad(C):
    T=C.reshape((d,)*(2*k)); q=0.0; G=np.zeros_like(T)
    for J in subs:
        w=(-t)**len(J); X=np.einsum(E[J],T); q+=w*np.vdot(X,X).real
        # embed X (x) delta on J
        Y=X
        # build full tensor: indices order rows, cols
        rows=[s for s in range(k) if s not in J]
        full=Y
        if J:
            delta=np.eye(d)
            # expand
            inner=''.join(L[s] for s in rows)+''.join(R[s] for s in rows)
            ops=[inner]+[L[s]+R[s] for s in J]
            outs=''.join(L[:k])+''.join(R[:k])
            full=np.einsum(','.join(ops)+'->'+outs, Y, *([delta]*len(J)))
        G+=w*full
    return q, G.reshape(N,N)
def f(x):
    z=x[:4*N]+1j*x[4*N:]; F=z[:2*N].reshape(N,2); A=z[2*N:].reshape(N,2)
    C=F@A.conj().T; n2=np.vdot(C,C).real
    q,G=qgrad(C); r=q/n2; H=(G-r*C)/n2
    gF=2*H@A; gA=2*H.conj().T@F
    g=np.concatenate([gF.ravel(),gA.ravel()])
    return r, np.concatenate([g.real,g.imag])
mu=(1-2*t)*(1-t)**(k-1)
rng=np.random.default_rng(seed); best=9
for tr in range(trials):
    x0=rng.standard_normal(8*N)
    res=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':4000,'gtol':1e-10})
    best=min(best,res.fun)
    print(f"trial {tr}: {res.fun:.10f}  ratio/mu {res.fun/mu:.8f}",flush=True)
print(f"d={d} k={k} t={t} best {best:.10f} mu {mu:.10f} best-mu {best-mu:.3e}")
