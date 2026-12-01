"""Task 1 (improved): c*_phi = inf_C (R_2/mu_2 - 1)/phi(d^2), ES seeded with families:
GHZ2 +/- (with weights), tilted spectators, random."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
seed=int(sys.argv[1]); gens=int(sys.argv[2])
rng=np.random.default_rng(seed)
def build(U,V): return np.einsum('kia,kja->kij',U,V.conj()).reshape(-1,3,3,3,3)
def score(U,V,phi):
    Cs=build(U,V); r=np.array([Rn(C) for C in Cs])/mu(2)
    d2=np.clip(1-sup2_batch(Cs,restarts=4,iters=25,rng=rng),0,1)
    return (r-1)/np.maximum(phi(d2),1e-12), r, d2
def seeds(K):
    U=np.zeros((K,9,2),complex);V=np.zeros((K,9,2),complex)
    e=np.eye(9)
    for k in range(K):
        t=k%4
        if t==0:   # GHZ2 with weights/phase
            w=rng.uniform(0.3,1); ph=np.exp(1j*rng.uniform(0,2*np.pi))
            U[k]=np.c_[e[0],e[4]]; V[k]=np.c_[e[0],w*ph*e[4]]
        elif t==1: # tilted spectator
            th=rng.uniform(0.2,np.pi/2); a=np.array([1,0,0]); b=np.array([np.cos(th),np.sin(th),0])
            U[k]=np.c_[np.kron([1,0,0],a),np.kron([0,1,0],a)]; V[k]=np.c_[np.kron([1,0,0],b),np.kron([0,1,0],b)]
        else:
            U[k]=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); V[k]=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2))
        U[k]+=0.05*(rng.standard_normal((9,2))+1j*rng.standard_normal((9,2))); V[k]+=0.05*(rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)))
    return U,V
for pn,phi in PHIS.items():
    K=64; U,V=seeds(K); f,r,d2=score(U,V,phi); sig=np.full(K,0.2); t=time.time()
    for g in range(gens):
        dU=rng.standard_normal(U.shape)+1j*rng.standard_normal(U.shape); dV=rng.standard_normal(V.shape)+1j*rng.standard_normal(V.shape)
        sc=sig[:,None,None]*np.linalg.norm(U,axis=(1,2))[:,None,None]/8
        U2=U+sc*dU; V2=V+sc*dV
        f2,r2,d22=score(U2,V2,phi); acc=f2<f
        U[acc]=U2[acc];V[acc]=V2[acc];f[acc]=f2[acc];r[acc]=r2[acc];d2[acc]=d22[acc]
        sig=np.clip(np.where(acc,sig*1.25,sig*0.9),1e-5,1)
    k=int(np.argmin(f)); C=build(U[k:k+1],V[k:k+1])[0]
    d2c,_=dist2(C,restarts=40); fc=(Rn(C)/mu(2)-1)/phi(d2c)
    o=np.argsort(f)[:5]
    print('%-12s c*<=%.5f (R/mu=%.5f d2=%.5f; careful recheck %.5f) top5 %s  %.0fs'%(pn,f[k],r[k],d2[k],fc,np.round(f[o],4),time.time()-t),flush=True)
    np.save('s2w_%d_%s.npy'%(seed,pn.replace('/','_').replace('(','').replace(')','').replace(',','_')),C)
