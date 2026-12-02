import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pol import *
rng=np.random.default_rng(7)
def randSL(s=1.0):
    M=rng.standard_normal((2,2))*s+1j*rng.standard_normal((2,2))*s+np.eye(2); return M/np.sqrt(np.linalg.det(M))
def Lor(A): return np.array([[0.5*np.trace(PA[m]@A@PA[n]@A.conj().T).real for n in range(4)] for m in range(4)])
def Rm(r): return np.array([[np.trace(r@np.kron(PA[m],PA[n])).real for n in range(4)] for m in range(4)])
def Rj(r): return np.kron(I2,redL(r))-r
def tr(x): return np.trace(x).real
def ptj(r): return r.reshape(2,2,2,2).transpose(2,1,0,3).reshape(4,4)
def rand_state(rank=4):
    G=rng.standard_normal((4,rank))+1j*rng.standard_normal((4,rank)); r=G@G.conj().T; return r/np.trace(r).real
eta=np.diag([1,-1,-1,-1.])
err={k:0 for k in ['S0','S1a','S1b','S2','S3marg','S3lam','S4','S6']}; slack5=1e9
# S0: FOS Lorentz form == trace form
for it in range(50):
    U=rand_frame(rng); V=rand_frame(rng); j=it%3
    r=rho_jL(frame_psi(U),j); s=rho_jL(frame_psi(V),j); A=randSL(1.5)
    R=Rm(r); S=Rm(s); L=Lor(A)
    vF=np.sum(np.diag(eta)[:,None]*(R@L.T)*S); vT=VA(A,r,s)
    err['S0']=max(err['S0'],abs(vF-vT))
    # S1: R_j identities
    err['S1a']=max(err['S1a'],np.abs(Rj(s)-np.kron(Y,I2)@ptj(s)@np.kron(Y,I2)).max())
    err['S1b']=max(err['S1b'],np.abs(Rj(s)-(0.5*np.eye(4)-s)).max())
# S2: SL x SL invariance  Tr[rho'^A R(rho')] = Tr[rho^{C^+AC} R(rho)]
for it in range(50):
    r=rand_state(); B=randSL(); C=randSL(); A=randSL()
    K=np.kron(B,C); rp=K@r@K.conj().T
    def f(A,r): KA=np.kron(I2,A); return tr(KA@r@KA.conj().T@Rj(r))
    err['S2']=max(err['S2'],abs(f(A,rp)-f(C.conj().T@A@C,r)))
# S3: normal form for full-rank rho
from scipy.optimize import minimize
bell=[np.array([1,0,0,1])/np.sqrt(2),np.array([0,1,1,0])/np.sqrt(2),np.array([0,1j,-1j,0])/np.sqrt(2),np.array([1,0,0,-1])/np.sqrt(2)]
def nf(r):
    def f(p):
        B=Aof(p[:8]); C=Aof(p[8:]); K=np.kron(B,C); return tr(K@r@K.conj().T)
    res=minimize(f,np.r_[np.eye(2).ravel(),np.zeros(4),np.eye(2).ravel(),np.zeros(4)]+0.01*rng.standard_normal(16),method='BFGS',options={'gtol':1e-12})
    K=np.kron(Aof(res.x[:8]),Aof(res.x[8:])); return K@r@K.conj().T
for it in range(10):
    r=rand_state(); rn=nf(r)
    mA=np.einsum('ajbj->ab',rn.reshape(2,2,2,2)); mL=redL(rn); s=tr(rn)
    err['S3marg']=max(err['S3marg'],np.abs(mA-s/2*I2).max(),np.abs(mL-s/2*I2).max())
    # T-state: eigenvalues of rn vs Wootters numbers (invariant)
    lam_r=wootters_lams(r); lam_n=wootters_lams(rn); ev=np.sort(np.linalg.eigvalsh(rn))[::-1]
    err['S3lam']=max(err['S3lam'],np.abs(lam_r-lam_n).max(),np.abs(lam_n-ev).max())
# S4/S5: Bell-diagonal formula and the linear bound
for it in range(200):
    mu=rng.random(4)**3; s=mu.sum(); rb=sum(mu[i]*np.outer(bell[i],bell[i].conj()) for i in range(4))
    A=randSL(rng.choice([0.3,1,3])); a=np.array([0.5*np.trace(PA[m]@A) for m in range(4)]); x=np.abs(a)**2
    P=[np.eye(4)]+[np.array([[abs(0.5*np.trace(PA[k]@PA[m]@PA[i]))**2 for i in range(4)] for k in range(4)]) for m in range(1,4)]
    Q=np.array([mu@P[m]@mu for m in range(4)]); w=0.5*Q.sum()-Q
    KA=np.kron(I2,A); val=tr(KA@rb@KA.conj().T@Rj(rb))
    err['S4']=max(err['S4'],abs(val-x@w),abs(Q.sum()-s**2))
    assert x.sum()>=1-1e-12 and all(2*x<=1+x.sum()+1e-12)
    slack5=min(slack5,x@w-w[0],Q[0]-Q[1:].max(),min(w[m]+w[n] for m in range(4) for n in range(4) if m!=n))
# S6: g(U,U) >= 2F - 4t  (and equality) on random frames and families
mins=1e9; maxd=0
fams={}
e=np.eye(8)
fams['GHZ']=[(e[0]+e[7])/np.sqrt(2),(e[0]-e[7])/np.sqrt(2)]
fams['onesite']=[e[0],e[4]]
W=(e[1]+e[2]+e[4])/np.sqrt(3); fams['W/flip']=[e[0],W]
for it in range(12):
    U=list(fams.values())[it] if it<3 else rand_frame(rng)
    for j in range(3):
        r=rho_jL(frame_psi(U),j); g,_=ginf(r,r,rng,nst=6)
        lam=wootters_lams(r); lb=2*lam.sum()**2-4*(lam**2).sum()
        mins=min(mins,g-lb); maxd=max(maxd,abs(g-lb))
print('max errors:',{k:'%.1e'%v for k,v in err.items()})
print('S5 min slack (linear bound, Q0>=Qm, w_m+w_n>=0): %.2e'%slack5)
print('S6 g(U,U)-(2F-4t): min %.2e  max|diff| %.2e'%(mins,maxd))
