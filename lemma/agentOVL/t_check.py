import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
torch.set_num_threads(1)
rng=np.random.default_rng(1)
for nA in [0,1,2]:
    n=nA+1
    mx=0
    for g in [0.0,0.3,0.7,0.99,1.0]:
        for tr in range(5):
            x=torch.tensor(rng.standard_normal(npar(nA)))
            al,be,u0,v0,u1,v1=build(x,g,nA,th=0.7 if tr%2 else None)
            F=frame(al,be,u1,v1,g,nA)
            zs,e0,e1,DU2,DV2=quantities(u0,u1,v0,v1,n)
            errs=[abs(sabs(zs).sum()-F['lhs']).item(),abs(e0-F['e0']).item(),abs(e1-F['e1']).item(),abs(DU2-F['DU2']).item(),abs(DV2-F['DV2']).item()]
            mx=max(mx,max(errs))
    print(nA,'max err',mx)
