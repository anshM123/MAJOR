import numpy as np, sys
sys.path.insert(0,'/home/user/MAJOR/lemma/agentH4')
import h4lib as h, ddelib as L
rng=np.random.default_rng(0)
for n in [2,3]:
    C=h.rank2(n,rng); s=0.4
    a=np.array([(-s)**k for k in range(n+1)])
    print(L.Eg(C,n,a), h.ratio(C,s,n))
    P,t=L.click_law(C,n); print(P, h.click_law(C,n), (P*(-(3*s-1))**np.arange(n+1)).sum())
    f,unp,nx=L.make_obj(n,a); x=rng.standard_normal(nx); v,g=f(x); e=rng.standard_normal(nx)*1e-6
    print((f(x+e)[0]-f(x-e)[0])/2, g@e)
