# Minimisers of r over rank-2 C (t=1/2), reusing mk_test.py's q/gradient code.
import numpy as np, itertools, sys
from scipy.optimize import minimize
from core import Ctx
def make_f(d,k,t):
    ctx=Ctx(d,k,t); N=d**k; L='abcdefgh'; R='ABCDEFGH'
    def qgrad(C):
        T=C.reshape((d,)*(2*k)); q=0.0; G=np.zeros_like(T)
        for J in ctx.subs:
            w=(-t)**len(J); X=np.einsum(ctx.E[J],T); q+=w*np.vdot(X,X).real
            Y=X
            if J:
                delta=np.eye(d)
                rows=[s for s in range(k) if s not in J]
                inner=''.join(L[s] for s in rows)+''.join(R[s] for s in rows)
                ops=[inner]+[L[s]+R[s] for s in J]
                outs=''.join(L[:k])+''.join(R[:k])
                Y=np.einsum(','.join(ops)+'->'+outs, Y, *([delta]*len(J)))
            G+=w*Y
        return q, G.reshape(N,N)
    def f(x):
        z=x[:4*N]+1j*x[4*N:]; F=z[:2*N].reshape(N,2); A=z[2*N:].reshape(N,2)
        C=F@A.conj().T; n2=np.vdot(C,C).real
        q,G=qgrad(C); r=q/n2; H=(G-r*C)/n2
        gF=2*H@A; gA=2*H.conj().T@F
        g=np.concatenate([gF.ravel(),gA.ravel()])
        return r, np.concatenate([g.real,g.imag])
    return f
if __name__=='__main__':
    d,k,trials,seed=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4])
    t=0.5; N=d**k; f=make_f(d,k,t)
    rng=np.random.default_rng(seed); found=[]
    for tr in range(trials):
        x0=rng.standard_normal(8*N)
        res=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':4000,'gtol':1e-10})
        z=res.x[:4*N]+1j*res.x[4*N:]; F=z[:2*N].reshape(N,2); A=z[2*N:].reshape(N,2)
        C=F@A.conj().T; C/=np.linalg.norm(C)
        found.append((res.fun,C))
        print(f"trial {tr}: r={res.fun:.3e}",flush=True)
    found.sort(key=lambda p:p[0])
    vals=np.array([p[0] for p in found])
    print('sorted r:', np.array2string(vals[:12],precision=3))
    np.save(f'data/min_k{k}_d{d}.npy', np.stack([p[1] for p in found[:8]]))
    np.save(f'data/minvals_k{k}_d{d}.npy', vals[:8])
