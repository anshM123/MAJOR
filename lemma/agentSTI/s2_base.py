"""Task 1: S_2(c) base.  For each phi compute c*_phi = inf_C (R_2/mu_2 - 1)/phi(d^2) adversarially.
S_2(c) holds iff c <= c*_phi."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)

def batchR(Cs):
    return np.array([Rn(C) for C in Cs])/mu(2)

def randC(K, scale=1.0):
    U=rng.standard_normal((K,9,2))+1j*rng.standard_normal((K,9,2))
    V=rng.standard_normal((K,9,2))+1j*rng.standard_normal((K,9,2))
    return U,V

def build(U,V):
    return np.einsum('kia,kja->kij',U,V.conj()).reshape(-1,3,3,3,3)

def score(U,V,phi):
    Cs=build(U,V)
    r=batchR(Cs)
    d2=np.clip(1-sup2_batch(Cs,restarts=4,iters=25),0,1)
    return (r-1)/np.maximum(phi(d2),1e-12), r, d2

results={}
for pn,phi in PHIS.items():
    best=(np.inf,None)
    # seeds: random, plus near-equality (P x |a><b>) perturbations
    K=48
    U,V=randC(K)
    # half the population near tilted-spectator / equality
    for k in range(K//2):
        th=rng.uniform(0,np.pi/2)
        a=np.array([1,0,0],complex); b=np.array([np.cos(th),np.sin(th),0],complex)
        u1=np.kron([1,0,0],a); u2=np.kron([0,1,0],a); v1=np.kron([1,0,0],b); v2=np.kron([0,1,0],b)
        eps=rng.uniform(0.01,0.5)
        U[k]=np.c_[u1,u2]+eps*U[k]/3; V[k]=np.c_[v1,v2]+eps*V[k]/3
    f,r,d2=score(U,V,phi)
    sig=np.full(K,0.3)
    t=time.time()
    for gen in range(60):
        dU,dV=randC(K)
        U2=U+sig[:,None,None]*dU*np.linalg.norm(U,axis=(1,2))[:,None,None]/6
        V2=V+sig[:,None,None]*dV*np.linalg.norm(V,axis=(1,2))[:,None,None]/6
        f2,r2,d22=score(U2,V2,phi)
        acc=f2<f
        U[acc]=U2[acc];V[acc]=V2[acc];f[acc]=f2[acc];r[acc]=r2[acc];d2[acc]=d22[acc]
        sig=np.where(acc,sig*1.3,sig*0.85); sig=np.clip(sig,1e-4,1)
    k=int(np.argmin(f))
    # recheck winner with careful distance
    C=build(U[k:k+1],V[k:k+1])[0]
    d2c,_=dist2(C,restarts=40)
    fc=(Rn(C)/mu(2)-1)/phi(d2c)
    print('%-12s c* <= %.5f  (R/mu=%.5f, d2=%.5f; recheck %.5f)  time %.0fs'%(pn,f[k],r[k],d2[k],fc,time.time()-t),flush=True)
    np.save('s2_worst_%s.npy'%pn.replace('/','_').replace('(','').replace(')','').replace(',','_'),C)
