import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
sys.argv=[sys.argv[0],'2','1','0','0.5','N']+sys.argv[1:]
import t_frac as TF
from adv import run
nA=int(sys.argv[6]); K=int(sys.argv[7]); which=sys.argv[8]; gs=[float(x) for x in sys.argv[9].split(',')]; seeded=int(sys.argv[10])
TF.nA=nA
TF.LAMS={'joint':[1.0],'sep':[0.0],'frac':[0.0,1.0]}[which]
rng=np.random.default_rng(5)
for g in gs:
    x0s=seedlist(g,K,rng) if seeded else None
    b,_=run(TF.fun,nA,g,None,K,int(1000*g),x0s=x0s)
    print('THR',which,'nA',nA,'seeded',seeded,'g',g,'min rel slack %.3e'%b,flush=True)
