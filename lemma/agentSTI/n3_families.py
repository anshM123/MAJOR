"""Task 2: inductive step S_2(c) -> S_3(c) on the targeted families. Also reports the weaker
'S_2(c) -> target at n=3' ratio (RHS = mu_3)."""
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
rng=np.random.default_rng(5)
K=int(sys.argv[1]) if len(sys.argv)>1 else 1000
fams={}
k3=lambda s: ket(s)
fams['GHZ3+']=from_vecs([k3('000'),k3('111')],[k3('000'),k3('111')],3)
fams['GHZ3-']=from_vecs([k3('000'),k3('111')],[k3('000'),-k3('111')],3)
a=np.array([1,0,0],complex); b=np.array([0.5,np.sqrt(3)/2,0],complex)
a3=np.kron(np.kron(a,a),a); b3=np.kron(np.kron(b,b),b)
fams['GSCI a3,b3']=from_vecs([a3,b3],[a3,b3],3)
for kk in (5,10,20):
    x=kk*k3('000')-k3('110'); y=kk*k3('100')-k3('002')-k3('211')
    fams['C_k k=%d'%kk]=from_vecs([x,y],[x,y],3)
u=25*k3('000')+k3('200')+k3('020')+5*k3('012'); v=25*k3('111')+5*k3('201')+5*k3('021')+k3('112')
aa=5*k3('000')+k3('011'); bb=5*k3('111')+k3('001')
fams['ua+vb killer']=from_vecs([u,v],[aa,bb],3)
P=np.diag([1,1,0]).astype(complex)
for th in (0.3,np.pi/2):
    bt=np.array([np.cos(th),np.sin(th),0],complex); e0=np.array([1,0,0],complex)
    M=np.kron(np.kron(P,np.outer(e0,bt.conj())),np.outer(e0,e0))
    fams['tilted th=%.2f'%th]=M.reshape((3,)*6)
# Dicke-flip: (P/sqrt2) x |p><q|, p = sum f_k D_{2,k}, q flips odd k
D0=np.kron(e0,e0); e1=np.array([0,1,0],complex); D1=(np.kron(e0,e1)+np.kron(e1,e0))/np.sqrt(2); D2=np.kron(e1,e1)
for dl in (0.15,0.4):
    f=np.array([np.sqrt(1-dl**2-dl**4/4), dl, dl**2/2]); f/=np.linalg.norm(f)
    p=f[0]*D0+f[1]*D1+f[2]*D2; qq=f[0]*D0-f[1]*D1+f[2]*D2
    fams['Dicke-flip f1=%.2f'%dl]=(np.kron(P/np.sqrt(2),np.outer(p,qq.conj()))).reshape((3,)*6)
# near-equality: equality + random normal-ish perturbation (rank 2 kept: perturb the vectors)
for eps in (0.05,0.2):
    U=np.c_[np.kron(np.kron([1,0,0],e0),e0),np.kron(np.kron([0,1,0],e0),e0)].astype(complex)
    dU=rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); dV=rng.standard_normal((27,2))+1j*rng.standard_normal((27,2))
    fams['near-eq eps=%.2f'%eps]=from_vecs(list((U+eps*dU/np.sqrt(27)).T),list((U+eps*dV/np.sqrt(27)).T),3)
for j in range(3):
    us=[rng.standard_normal(27)+1j*rng.standard_normal(27) for _ in range(2)]; vs=[rng.standard_normal(27)+1j*rng.standard_normal(27) for _ in range(2)]
    fams['random %d'%j]=from_vecs(us,vs,3)
names=list(fams) if len(sys.argv)<3 else [n for n in fams if sys.argv[2] in n]
for name in names:
    C=fams[name]; t=time.time()
    d2C,_=dist2(C,restarts=30)
    data=step_data(C,K=K,rng=np.random.default_rng(7))
    line='%-20s R/mu=%.4f d2=%.4f p=%s b/(15mu3)=%s'%(name,Rn(C)/mu(3),d2C,np.round([D['p'] for D in data],3),np.round([D['b']/15/mu(3) for D in data],3))
    print(line); 
    for pn,phi in PHIS.items():
        s=[]
        for c in CS:
            r,per,se=step_ratio(data,d2C,c,phi)
            rt,_,_=step_ratio(data,0.0,c,lambda x: 0*x+(x>-1)*0 if False else np.minimum(x,np.inf)*0) if False else (None,None,None)
            # target-only RHS: mu_3
            lbs=r*(1+c*phi(np.array(d2C)))
            s.append('c=%.2f: %.3f(+-%.3f) tgt %.3f'%(c,r,se,lbs))
        print('   %-12s '%pn+' | '.join(s))
    print('   time %.0fs'%(time.time()-t),flush=True)
