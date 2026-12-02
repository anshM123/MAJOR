import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
sys.argv=[sys.argv[0],'2','1','0','0.5','N']+sys.argv[1:]
import t_frac as TF
from adv import run
K=int(sys.argv[6]); which=sys.argv[7]; gs=[float(x) for x in sys.argv[8].split(',')]
rng=np.random.default_rng(3)
for g in gs:
    x0s=seedlist(g,K,rng)
    if which=='frac': TF.LAMS=[0,0.25,0.5,0.75,1.0]
    elif which=='joint': TF.LAMS=[1.0]
    elif which=='sep': TF.LAMS=[0.0]
    b,_=run(TF.fun,2,g,None,K,0,x0s=x0s)
    print('SEEDED',which,'g',g,'min rel slack %.3e'%b,flush=True)
