"""Agent M library. General weighted partial-trace forms on rank-2 C=UV^dag over (C^d)^{(x)k}.
f_w(C) = sum_J w[|J|] ||Tr_J C||_F^2  (w indexed by |J|), analytic gradient."""
import numpy as np, itertools
from math import comb
from scipy.optimize import minimize
L='abcdefghij'; R='ABCDEFGHIJ'
class Form:
    def __init__(s,d,k):
        s.d,s.k,s.N=d,k,d**k
        s.subs=[J for r in range(k+1) for J in itertools.combinations(range(k),r)]
        s.ein={}; s.emb={}
        for J in s.subs:
            rows=list(L[:k]); cols=list(R[:k])
            for q in J: cols[q]=rows[q]
            out=''.join(rows[q] for q in range(k) if q not in J)+''.join(cols[q] for q in range(k) if q not in J)
            s.ein[J]=''.join(rows)+''.join(cols)+'->'+out
            inner=''.join(L[q] for q in range(k) if q not in J)+''.join(R[q] for q in range(k) if q not in J)
            s.emb[J]=','.join([inner]+[L[q]+R[q] for q in J])+'->'+''.join(L[:k])+''.join(R[:k])
    def avec(s,C):
        """a_j = sum_{|J|=j} ||Tr_J C||^2 / ||C||^2"""
        T=C.reshape((s.d,)*(2*s.k)); a=np.zeros(s.k+1)
        for J in s.subs:
            X=np.einsum(s.ein[J],T); a[len(J)]+=np.vdot(X,X).real
        return a/np.vdot(C,C).real
    def fg(s,C,w):
        T=C.reshape((s.d,)*(2*s.k)); f=0.0; G=np.zeros_like(T); I=np.eye(s.d)
        for J in s.subs:
            ww=w[len(J)]
            if ww==0: continue
            X=np.einsum(s.ein[J],T); f+=ww*np.vdot(X,X).real
            G+=ww*(np.einsum(s.emb[J],X,*([I]*len(J))) if J else X)
        return f,G.reshape(s.N,s.N)
    def ratio_obj(s,w,r=2,herm=None):
        N=s.N
        def f(x):
            z=x[:2*r*N]+1j*x[2*r*N:]; U=z[:r*N].reshape(N,r); V=z[r*N:].reshape(N,r)
            C=U@V.conj().T; n2=np.vdot(C,C).real
            q,G=s.fg(C,w); rr=q/n2; H=(G-rr*C)/n2
            g=np.concatenate([(2*H@V).ravel(),(2*H.conj().T@U).ravel()])
            return rr,np.concatenate([g.real,g.imag])
        return f
    def minimize(s,w,rng,starts=10,r=2,maxiter=6000,verbose=False):
        f=s.ratio_obj(w,r); best=(np.inf,None)
        for i in range(starts):
            x0=rng.standard_normal(4*r*s.N)
            res=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':maxiter,'gtol':1e-11,'ftol':1e-15})
            if verbose: print(f'  start {i}: {res.fun:.10f}',flush=True)
            if res.fun<best[0]: best=(res.fun,res.x)
        return best
    def C_of(s,x,r=2):
        N=s.N; z=x[:2*r*N]+1j*x[2*r*N:]; U=z[:r*N].reshape(N,r); V=z[r*N:].reshape(N,r); return U@V.conj().T
def wB(k,j):
    """weights of sum_{|S|=j} R_S(1/2):  sum_i (-1/2)^i C(k-i,j-i) a_i"""
    return [(-0.5)**i*comb(k-i,j-i) if i<=j else 0.0 for i in range(k+1)]
def Bbound(k,j): return comb(k-1,j)*2.0**(-j)
def wq(k,t): return [(-t)**i for i in range(k+1)]
def mu(k,t): return (1-2*t)*(1-t)**(k-1)
