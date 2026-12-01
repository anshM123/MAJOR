"""Extended invariant (d, b_1..b_n, tau=|Tr C|^2/|C|^2): search its fibre through |0^n><0^n| for R < 3 mu_n.
At n=2 the fibre is exact (R2 = 1 - s(b1+b2) - s^2 tau, PROVED). At n=3: R3 = 1 - s sum b - s^2 sum_{i<j} |Tr_ij C|^2/|C|^2 + 2 s^3 tau."""
import sys; sys.path.insert(0,'.')
import numpy as np, time
from scipy.optimize import minimize
from libn import *
from envn import verify
n=int(sys.argv[1]); NST=int(sys.argv[2]); D=0.5; B=0.6**(n-1)
def solve(x0,seed):
    st=dict(rng=np.random.default_rng(seed))
    def E(x):
        k=x.tobytes()
        if st.get('k')==k: return st['o']
        C,U,V=C_of(x,n); q=quants(C,n,grad=True)
        ov,F,w=overlap(C,n,starts=2,iters=20,rng=st['rng'],warm=st.get('w')); st['w']=w
        N=q['N']; z=np.trace(F@C); gd=-(z*F/(2*N)-ov*C/N); t=np.trace(C); tau=abs(t)**2/N
        gt=(t*np.eye(3**n)-tau*C)/N
        o=dict(R=q['R'],b=q['b'],d2=1-ov,tau=tau,jR=real_grad(q['gR'],U,V),jb=[real_grad(g,U,V) for g in q['gb']],jd=real_grad(gd,U,V),jt=real_grad(gt,U,V))
        st['k']=k; st['o']=o; return o
    cons=[dict(type='eq',fun=lambda x: np.concatenate([[E(x)['d2']-D,E(x)['tau']-1.0],E(x)['b']-B]),
               jac=lambda x: np.array([E(x)['jd'],E(x)['jt']]+E(x)['jb']))]
    x0=x0/np.linalg.norm(x0)*6
    return minimize(lambda x:E(x)['R'],x0,jac=lambda x:E(x)['jR'],constraints=cons,method='SLSQP',options=dict(maxiter=400,ftol=1e-13)).x
P=np.zeros((3**n,3**n),complex); P[0,0]=1; base=x_of_C(P); rng=np.random.default_rng(0); best=None
for s in range(NST):
    x=solve(base+0.3*rng.standard_normal(len(base))*np.linalg.norm(base)/np.sqrt(len(base)),s)
    ok,rep=verify(n,x,D,B,'eq'); C=C_of(x,n)[0]; tau=abs(np.trace(C))**2/np.vdot(C,C).real
    ok&=abs(tau-1)<3e-6
    print('  start',s,ok,round(rep['Rmu'],5),np.round(rep['b'],5),'tau',round(tau,6),flush=True)
    if ok and (best is None or rep['Rmu']<best): best=rep['Rmu']
print('n=%d (d,b_i,tau)-fibre of the product: best R/mu = %s (product: 3)'%(n,best))
