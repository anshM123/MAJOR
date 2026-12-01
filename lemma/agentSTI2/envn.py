"""Envelope witnesses at general n: minimise R_n subject to d^2 = D and the beta-mode constraint on b_i."""
import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
from libn import *

def solve(n,D,B,mode,x0,seed=0,maxiter=300):
    st=dict(rng=np.random.default_rng(seed))
    def E(x):
        k=x.tobytes()
        if st.get('k')==k: return st['o']
        C,U,V=C_of(x,n); q=quants(C,n,grad=True)
        ov,F,w=overlap(C,n,starts=2,iters=20,rng=st['rng'],warm=st.get('w')); st['w']=w
        N=q['N']; z=np.trace(F@C); gd=-(z*F/(2*N)-ov*C/N)
        o=dict(R=q['R'],b=q['b'],d2=1-ov,jR=real_grad(q['gR'],U,V),jb=[real_grad(g,U,V) for g in q['gb']],jd=real_grad(gd,U,V))
        st['k']=k; st['o']=o; return o
    cons=[dict(type='eq',fun=lambda x: np.array([E(x)['d2']-D]),jac=lambda x: E(x)['jd'][None])]
    if mode=='eq':
        cons.append(dict(type='eq',fun=lambda x: E(x)['b']-B,jac=lambda x: np.array(E(x)['jb'])))
    elif mode=='mean':
        cons.append(dict(type='eq',fun=lambda x: np.array([E(x)['b'].mean()-B]),jac=lambda x: np.mean(E(x)['jb'],0)[None]))
    elif mode=='max':
        cons.append(dict(type='eq',fun=lambda x: np.array([E(x)['b'][0]-B]),jac=lambda x: E(x)['jb'][0][None]))
        cons.append(dict(type='ineq',fun=lambda x: B-E(x)['b'][1:],jac=lambda x: -np.array(E(x)['jb'][1:])))
    elif mode=='min':
        cons.append(dict(type='eq',fun=lambda x: np.array([E(x)['b'][0]-B]),jac=lambda x: E(x)['jb'][0][None]))
        cons.append(dict(type='ineq',fun=lambda x: E(x)['b'][1:]-B,jac=lambda x: np.array(E(x)['jb'][1:])))
    x0=x0/np.linalg.norm(x0)*6
    r=minimize(lambda x: E(x)['R'],x0,jac=lambda x: E(x)['jR'],constraints=cons,method='SLSQP',options=dict(maxiter=maxiter,ftol=1e-13))
    return r.x

def bmode(b,mode):
    return {'eq':b[0],'mean':b.mean(),'max':b.max(),'min':b.min()}[mode]

def verify(n,x,D,B,mode,tol=3e-6):
    C,_,_=C_of(x,n); q=quants(C,n)
    ov,_,_=overlap(C,n,starts=25,iters=60,rng=np.random.default_rng(77)); d2=1-ov; b=q['b']
    ok=abs(d2-D)<tol
    if mode=='eq': ok&=bool(np.all(abs(b-B)<tol))
    if mode=='mean': ok&=abs(b.mean()-B)<tol
    if mode=='max': ok&=abs(b.max()-B)<tol
    if mode=='min': ok&=abs(b.min()-B)<tol
    return ok,dict(Rmu=q['R']/mu(n),b=b,d2=d2)

def best_at(n,D,B,mode,x_feas,nstart=4,seed=0,noise=0.3,extra=()):
    rng=np.random.default_rng(seed); best=None
    starts=[x_feas]+[x_feas+noise*rng.standard_normal(len(x_feas))*np.linalg.norm(x_feas)/np.sqrt(len(x_feas)) for _ in range(nstart-2)]+[rng.standard_normal(len(x_feas))]+list(extra)
    for t,x0 in enumerate(starts):
        try: x=solve(n,D,B,mode,x0,seed=seed+t)
        except Exception as e: continue
        ok,rep=verify(n,x,D,B,mode)
        if ok and (best is None or rep['Rmu']<best[1]['Rmu']): best=(x,rep)
    return best

def ghz_point(n,m,tau):
    A=np.sqrt(m); Bm=np.sqrt(1-m)
    c=(tau-1)/(2*A*Bm) if Bm>0 else 1.0
    C=ghz(n,A,Bm*np.exp(1j*np.arccos(np.clip(c,-1,1))))
    b=0.6**(n-1)+(-S)**(n-1)*(tau-1)
    return x_of_C(C),1-m/2,b

if __name__=='__main__':
    import time
    n=3
    for mode in ['eq','mean','max','min']:
        for (m,tau) in [(0.8,1.0),(0.5,1.0),(0.8,0.2)]:
            x,D,B=ghz_point(n,m,tau); t=time.time()
            res=best_at(n,D,B,mode,x,nstart=3)
            print(mode,'m=%.2f tau=%.2f GHZ R/mu=%.4f (5-6beta=%.4f)'%(m,tau,quants(C_of(x,n)[0],n)['R']/mu(n),5-6*B/(15*mu(n))),
                  'best',None if res is None else (round(res[1]['Rmu'],4),np.round(res[1]['b'],4)),'%.0fs'%(time.time()-t),flush=True)
