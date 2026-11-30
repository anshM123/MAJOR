import sys,numpy as np
import stabscan as S
S.rng=np.random.default_rng(7)
for b in [3,4,5,6,7]:
    tr=600 if b<7 else 150
    mins=None; maxtl=0; cnt=0
    for t in range(tr):
        G,N=S.random_code(b); lam,dN,dist=S.eigs(G,N,b)
        if dN<2: continue
        cnt+=1
        tl=[lam[k] for k in lam if k!=(0,0)]; lI=lam[(0,0)]
        r=lI/np.mean(tl)
        if mins is None or r<mins[0]: mins=(r,lI,min(tl),max(tl),dist)
        maxtl=max(maxtl,max(tl))
    print('b=%d balanced codes %d: min lam_I/mean(lam_tl)=%.4f (lam_I=%.4f, tl in [%.4f,%.4f], d=%d); max traceless eig seen %.4f'%((b,cnt)+mins+(maxtl,)))
