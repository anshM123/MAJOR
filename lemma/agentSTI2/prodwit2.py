"""Real 2-qubit witness at the product point, optimisation directly in real 4x4 rank-2 parametrisation."""
import sys; sys.path.insert(0,'.')
import numpy as np
from scipy.optimize import minimize
from lib2 import *
from ov2 import overlap
emb=np.zeros((9,4))
for k,(a,b) in enumerate([(0,0),(0,1),(1,0),(1,1)]): emb[3*a+b,k]=1
def Cy(y): U=y[:8].reshape(4,2); V=y[8:].reshape(4,2); return emb@(U@V.T)@emb.T,U,V
def rg(G,U,V):
    Gq=emb.T@G@emb; return np.concatenate([(2*(Gq@V)).real.ravel(),(2*(Gq.conj().T@U)).real.ravel()])
def solve(y0,seed):
    st={}; rng=np.random.default_rng(seed)
    def E(y):
        k=y.tobytes()
        if st.get('k')==k: return st['o']
        C,U,V=Cy(y); q,g=grads(C); ov,F,w=overlap(C,starts=3,iters=25,rng=rng,warm=st.get('w')); st['w']=w
        N=q['N']; z=np.trace(F@C); gd=-(z*F/(2*N)-ov*C/N)
        jb1=rg(g['b1'],U,V); jb2=rg(g['b2'],U,V); jt=rg(g['tau'],U,V)
        o=dict(q=q,d2=1-ov,jb1=jb1,jb2=jb2,jR=-S*(jb1+jb2)-S*S*jt,jd=rg(gd,U,V)); st['k']=k; st['o']=o; return o
    cons=[dict(type='eq',fun=lambda y: np.array([E(y)['d2']-0.5,E(y)['q']['b1']-0.6,E(y)['q']['b2']-0.6]),
               jac=lambda y: np.array([E(y)['jd'],E(y)['jb1'],E(y)['jb2']]))]
    r=minimize(lambda y: E(y)['q']['R'],y0/np.linalg.norm(y0)*3,jac=lambda y:E(y)['jR'],constraints=cons,method='SLSQP',options=dict(maxiter=500,ftol=1e-14))
    return r.x
rng=np.random.default_rng(1); best=None
for t in range(40):
    y=solve(rng.standard_normal(16),t); C,_,_=Cy(y); C=C/np.sqrt(np.vdot(C,C).real); q=quants(C)
    ov=overlap(C,starts=30,iters=80)[0]
    if abs(ov-0.5)<1e-7 and abs(q['b1']-.6)<1e-7 and abs(q['b2']-.6)<1e-7 and (best is None or q['R']<best[0]): best=(q['R'],C)
print('real qubit best R/mu2',best[0]/MU2)
C=best[1]; Cq=emb.T@C@emb
np.set_printoptions(precision=5,suppress=True,linewidth=150)
print(Cq); print('sym?',np.linalg.norm(Cq-Cq.T)); 
Fsw=np.eye(4)[[0,2,1,3]]; print('swap-sym?',np.linalg.norm(Fsw@Cq@Fsw-Cq))
print('eig',np.linalg.eigvals(Cq)); print('trace',np.trace(Cq))
np.save('prodwit_real.npy',Cq)
