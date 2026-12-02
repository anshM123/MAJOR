import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
from adv import run
_a=sys.argv[1:]; sys.argv=[sys.argv[0],'2','1','0','0.5','N']
import t_part3 as TP
g=float(_a[0]); K=int(_a[1])
for nA in [1,2]:
    TP.nA=nA
    for i,P in enumerate(TP.PARTS):
        def fun(al,be,u1,v1,g,nA):
            F=frame(al,be,u1,v1,g,nA); B=TP.Bpart(al,be,F,g,P); return (F['rhs']-B)/F['rhs']
        rng=np.random.default_rng(1)
        x0s=seedlist(g,K,rng) if nA==2 else None
        b,_=run(fun,nA,g,None,K,5,x0s=x0s)
        print('EACH g',g,'nA',nA,'part',P,'min rel slack %.3e'%b,flush=True)
