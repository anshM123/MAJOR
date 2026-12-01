"""Task 1 (v3): c*_phi = inf_C (R_2/mu_2 - 1)/phi(d^2).  ES, exact seeds (GHZ2-, tilted th=pi/2, theta grid)
+ random seeds, small adaptive steps, objective uses a feasible-E distance (upper bound on d -> conservative
for c* is NOT guaranteed; winners rechecked with 40 restarts)."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
seed=int(sys.argv[1]); gens=int(sys.argv[2]); pn=sys.argv[3]
phi=PHIS[pn]; rng=np.random.default_rng(seed)
def build(U,V): return np.einsum('kia,kja->kij',U,V.conj()).reshape(-1,3,3,3,3)
def score(U,V):
    Cs=build(U,V); r=np.array([Rn(C) for C in Cs])/mu(2)
    d2=np.clip(1-sup2_batch(Cs,restarts=4,iters=25,rng=rng),0,1)
    return (r-1)/np.maximum(phi(d2),1e-12), r, d2
K=48; U=np.zeros((K,9,2),complex);V=np.zeros((K,9,2),complex); e=np.eye(9)
for k in range(K):
    if k<4: U[k]=np.c_[e[0],e[4]]; V[k]=np.c_[e[0],-e[4]]
    elif k<16:
        th=np.pi/2*(k-3)/12; a=np.array([1,0,0]); b=np.array([np.cos(th),np.sin(th),0])
        U[k]=np.c_[np.kron([1,0,0],a),np.kron([0,1,0],a)]; V[k]=np.c_[np.kron([1,0,0],b),np.kron([0,1,0],b)]
    else:
        U[k]=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2)); V[k]=rng.standard_normal((9,2))+1j*rng.standard_normal((9,2))
f,r,d2=score(U,V); sig=np.where(np.arange(K)<16,0.01,0.1); t=time.time()
print('seed scores',np.round(f[:16],4),flush=True)
for g in range(gens):
    sc=sig[:,None,None]*np.linalg.norm(U,axis=(1,2))[:,None,None]/6
    U2=U+sc*(rng.standard_normal(U.shape)+1j*rng.standard_normal(U.shape)); V2=V+sc*(rng.standard_normal(V.shape)+1j*rng.standard_normal(V.shape))
    f2,r2,d22=score(U2,V2); acc=f2<f
    U[acc]=U2[acc];V[acc]=V2[acc];f[acc]=f2[acc];r[acc]=r2[acc];d2[acc]=d22[acc]
    sig=np.clip(np.where(acc,sig*1.3,sig*0.85),1e-4,0.5)
    if g%25==0: print('gen',g,'best %.5f'%f.min(),'%.0fs'%(time.time()-t),flush=True)
o=np.argsort(f)[:4]
for k in o:
    C=build(U[k:k+1],V[k:k+1])[0]; d2c,_=dist2(C,restarts=40)
    print('%-12s cand c*<=%.5f  R/mu=%.5f d2=%.5f  careful %.5f'%(pn,f[k],r[k],d2[k],(Rn(C)/mu(2)-1)/phi(d2c)),flush=True)
np.save('s2v3_%s_%d.npy'%(pn.replace('/','_').replace('(','').replace(')','').replace(',','_'),seed),build(U[o[:1]],V[o[:1]])[0])
