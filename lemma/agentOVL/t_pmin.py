# min(proof chain [[0,r],[c]], joint [[0,c,r]]) vs RHS
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
from ovlproof import *
from adv import run
sys.argv=[sys.argv[0],'2','1','0','0.5','N']+sys.argv[1:]
import t_part3 as TP
import t_pchain as PC
nA=int(sys.argv[6]); K=int(sys.argv[7]); gs=[float(x) for x in sys.argv[8].split(',')]; seeded=int(sys.argv[9])
TP.nA=nA
def fun(al,be,u1,v1,g,nA):
    B1,F=PC.Bchain(al,be,u1,v1,g,nA)
    B2=TP.Bpart(al,be,F,g,[[0,1,2]])
    return (F['rhs']-torch.minimum(B1,B2))/F['rhs']
rng=np.random.default_rng(13)
for g in gs:
    x0s=seedlist(g,K,rng) if seeded else None
    b,_=run(fun,nA,g,None,K,int(100*g)+2,x0s=x0s)
    print('PMIN nA',nA,'seeded',seeded,'g',g,'min rel slack %.3e'%b,flush=True)
