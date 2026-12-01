"""Task 2: adversarial (ES) minimisation of the step ratio at n=3 for one (c, phi).
Cheap Haar estimate (common random pairs, K small), winners re-evaluated with K=1000."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
pn=sys.argv[1]; c=float(sys.argv[2]); gens=int(sys.argv[3]); seed=int(sys.argv[4]); tgt=len(sys.argv)>5 and sys.argv[5]=='tgt'
phi=PHIS[pn]; rng=np.random.default_rng(seed); K=96
def build(U,V): return np.einsum('ia,ja->ij',U,V.conj()).reshape((3,)*6)
def ratio(U,V,K=K,full=False):
    C=build(U,V)
    sup,_=sup_overlap(C,restarts=4 if not full else 30,iters=30)
    d2C=max(0,1-sup)
    data=step_data(C,K=K,rng=np.random.default_rng(99),restarts=2 if not full else 4,iters=20 if not full else 30)
    r,per,se=step_ratio(data,d2C,c,phi)
    if tgt: r=r*(1+c*phi(np.array(d2C)))   # RHS = mu_3 only
    return r,d2C,Rn(C)/mu(3)
e=np.eye(27)
pop=[]
for k in range(8):
    if k<2:
        U=np.c_[e[0],e[13]].astype(complex); V=U.copy()
        if k==1: U=U+0.02*(rng.standard_normal((27,2))+1j*rng.standard_normal((27,2))); V=V+0.02*(rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)))
    else:
        U=rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); V=rng.standard_normal((27,2))+1j*rng.standard_normal((27,2))
    pop.append([U,V,ratio(U,V)[0],0.3])
t=time.time()
for g in range(gens):
    for m in pop:
        U,V,f,sig=m
        sc=sig*np.linalg.norm(U)/10
        U2=U+sc*(rng.standard_normal(U.shape)+1j*rng.standard_normal(U.shape)); V2=V+sc*(rng.standard_normal(V.shape)+1j*rng.standard_normal(V.shape))
        f2=ratio(U2,V2)[0]
        if f2<f: m[0],m[1],m[2],m[3]=U2,V2,f2,min(sig*1.3,1)
        else: m[3]=max(sig*0.85,1e-3)
    if g%10==0: print('gen',g,'best',min(m[2] for m in pop),'%.0fs'%(time.time()-t),flush=True)
pop.sort(key=lambda m:m[2])
for m in pop[:3]:
    r,d2,R=ratio(m[0],m[1],K=1000,full=True)
    print('final cheap %.4f  careful %.4f  d2C=%.4f R/mu=%.4f'%(m[2],r,d2,R),flush=True)
np.save('n3adv_%s_%s_%d_%s.npy'%(pn.replace('/','_').replace('(','').replace(')','').replace(',','_'),c,seed,'tgt' if tgt else 'step'),np.array([pop[0][0],pop[0][1]]))
