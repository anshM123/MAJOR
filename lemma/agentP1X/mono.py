# monotonicity of P1 slack under B-compression, (dA=2, dB=3) -> (2,2)
import sys; sys.path.insert(0,'.')
import numpy as np; from scipy.optimize import minimize
eps=np.array([[0.,1.],[-1.,0.]])
def ellA(X,Y,d):
    C=X@Y.conj().T; T=C.reshape(2,d,2,d); trA=np.einsum('aiaj->ij',T)
    return np.vdot(C,C).real-np.vdot(trA,trA).real
def Tm(X,d): t=X.reshape(2,d,2); return np.einsum('ac,kl,abk,cdl->bd',eps,eps,t,t)
def slack(X,Y,d): return ellA(X,Y,d)+0.5*np.linalg.norm(Tm(X,d))*np.linalg.norm(Tm(Y,d))
def comp(X): return X.reshape(2,3,2)[:,:2,:].reshape(4,2)
def S2(X):
    t=X.reshape(2,2,2); return np.einsum('bd,kl,abk,cdl->ac',eps,eps,t,t)
def dp(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
def unpack(p):
    q=p[:24]+1j*p[24:]; return q[:12].reshape(6,2),q[12:].reshape(6,2)
def mono(p):
    X,Y=unpack(p); return (slack(X,Y,3)-slack(comp(X),comp(Y),2))/(np.linalg.norm(X)**2*np.linalg.norm(Y)**2)
def single(p):
    X,Y=unpack(p); return (slack(X,Y,3)-0.5*abs(dp(S2(comp(X)),S2(comp(Y)))))/(np.linalg.norm(X)**2*np.linalg.norm(Y)**2)
rng=np.random.default_rng(int(sys.argv[1]))
for nm,f in [('monotone',mono),('single-plane P1x(2,3)',single)]:
    best=[]
    for s in range(int(sys.argv[2])):
        r=minimize(f,rng.standard_normal(48),method='L-BFGS-B',options={'maxiter':5000}); best.append(r.fun)
    print(nm,sorted(best)[:5],flush=True)
