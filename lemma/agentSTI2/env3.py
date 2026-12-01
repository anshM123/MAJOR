"""n=2 envelope upper estimates E2^mode(D,B) by SLSQP with exact gradients.
modes: eq (b1=b2=B), mean ((b1+b2)/2=B), max (b1=B>=b2), min (b1=B<=b2).  Objective: minimise R_2.
d^2 enters through the (fast, warm-started) overlap; final point re-verified with many restarts."""
import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
from lib2 import *
from ov2 import overlap

def ev(x, st):
    k=x.tobytes()
    if st.get('k')==k: return st['out']
    C,U,V=C_of(x); q,g=grads(C)
    ov,F,w=overlap(C, starts=3, iters=25, rng=st['rng'], warm=st.get('warm')); st['warm']=w
    N=q['N']; z=np.trace(F@C)
    gd2=-(z*F/(2*N)-ov*C/N)
    jb1=real_grad(g['b1'],U,V); jb2=real_grad(g['b2'],U,V); jt=real_grad(g['tau'],U,V)
    out=dict(q=q,d2=1-ov,jb1=jb1,jb2=jb2,jR=-S*(jb1+jb2)-S*S*jt,jd2=real_grad(gd2,U,V))
    st['k']=k; st['out']=out; return out

def solve(D,B,mode,x0,seed=0,maxiter=400):
    st=dict(rng=np.random.default_rng(seed))
    E=lambda x: ev(x,st)
    f=lambda x: E(x)['q']['R']; fj=lambda x: E(x)['jR']
    cons=[dict(type='eq',fun=lambda x: np.array([E(x)['d2']-D]),jac=lambda x: E(x)['jd2'][None])]
    if mode=='eq':
        cons.append(dict(type='eq',fun=lambda x: np.array([E(x)['q']['b1']-B,E(x)['q']['b2']-B]),jac=lambda x: np.array([E(x)['jb1'],E(x)['jb2']])))
    elif mode=='mean':
        cons.append(dict(type='eq',fun=lambda x: np.array([(E(x)['q']['b1']+E(x)['q']['b2'])/2-B]),jac=lambda x: ((E(x)['jb1']+E(x)['jb2'])/2)[None]))
    elif mode=='max':
        cons.append(dict(type='eq',fun=lambda x: np.array([E(x)['q']['b1']-B]),jac=lambda x: E(x)['jb1'][None]))
        cons.append(dict(type='ineq',fun=lambda x: np.array([B-E(x)['q']['b2']]),jac=lambda x: -E(x)['jb2'][None]))
    elif mode=='min':
        cons.append(dict(type='eq',fun=lambda x: np.array([E(x)['q']['b1']-B]),jac=lambda x: E(x)['jb1'][None]))
        cons.append(dict(type='ineq',fun=lambda x: np.array([E(x)['q']['b2']-B]),jac=lambda x: E(x)['jb2'][None]))
    x0=x0/np.linalg.norm(x0)*6
    r=minimize(f,x0,jac=fj,constraints=cons,method='SLSQP',options=dict(maxiter=maxiter,ftol=1e-13))
    return r.x

def verify(x,D,B,mode,tol=2e-6):
    C,_,_=C_of(x); q=quants(C)
    ov,_,_=overlap(C,starts=40,iters=80,rng=np.random.default_rng(77)); d2v=1-ov
    b1,b2=q['b1'],q['b2']
    ok=abs(d2v-D)<tol
    if mode=='eq': ok&= abs(b1-B)<tol and abs(b2-B)<tol
    if mode=='mean': ok&= abs((b1+b2)/2-B)<tol
    if mode=='max': ok&= abs(b1-B)<tol and b2<=B+tol
    if mode=='min': ok&= abs(b1-B)<tol and b2>=B-tol
    return ok, dict(R=q['R'],Rmu=q['R']/MU2,b1=b1,b2=b2,tau=q['tau'],d2=d2v)

def ghz_x(a,b):
    U=np.zeros((9,2),complex); V=np.zeros((9,2),complex)
    U[0,0]=a; V[0,0]=1; U[4,1]=b; V[4,1]=1
    return np.concatenate([U.real.ravel(),U.imag.ravel(),V.real.ravel(),V.imag.ravel()])

def ghz_point(m,tau):
    """GHZ2(a,b) with |a|^2=m,|b|^2=1-m, |a+b|^2=tau. returns (x, D, B)"""
    A=np.sqrt(m); Bm=np.sqrt(1-m)
    c=(tau-1)/(2*A*Bm) if Bm>0 else 1.0
    ph=np.arccos(np.clip(c,-1,1))
    x=ghz_x(A,Bm*np.exp(1j*ph))
    return x, 1-m/2, 1-S*tau

def best_at(D,B,mode,x_feas,nstart=4,seed=0,noise=0.3):
    rng=np.random.default_rng(seed); best=None
    for t in range(nstart):
        if t==0: x0=x_feas.copy()
        elif t<nstart-1: x0=x_feas+noise*rng.standard_normal(72)*np.linalg.norm(x_feas)/6
        else: x0=rng.standard_normal(72)
        try: x=solve(D,B,mode,x0,seed=seed+t)
        except Exception as e: continue
        ok,rep=verify(x,D,B,mode)
        if ok and (best is None or rep['R']<best[1]['R']): best=(x,rep)
    return best

if __name__=='__main__':
    import time
    for mode in ['eq','mean','max','min']:
        for (m,tau) in [(0.8,1.0),(0.8,0.2),(0.5,1.0)]:
            x,D,B=ghz_point(m,tau); t=time.time()
            res=best_at(D,B,mode,x,nstart=3)
            print(mode,'m=%.2f tau=%.2f D=%.3f B=%.3f GHZ R/mu=%.4f'%(m,tau,D,B,(1-2*S*B-S*S*tau)/MU2),
                  'best', None if res is None else {k:round(v,5) for k,v in res[1].items()}, '%.1fs'%(time.time()-t),flush=True)
