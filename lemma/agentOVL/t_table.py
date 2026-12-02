import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
from ovlproof import *
from adv import run
_a=sys.argv[1:]; sys.argv=[sys.argv[0],'2','1','0','0.5','N']
import t_part3 as TP
import t_pchain as PC
nA=int(_a[0]); K=int(_a[1]); gs=[float(x) for x in _a[2].split(',')]; th=None if _a[3]=='N' else float(_a[3])
TP.nA=nA
def mk(which):
    def fun(al,be,u1,v1,g,nA):
        if which=='AH':
            F=frame(al,be,u1,v1,g,nA); return (F['rhs']-F['lhs'])/F['rhs']
        Bp,F=PC.Bchain(al,be,u1,v1,g,nA)
        if which=='chain': return (F['rhs']-Bp)/F['rhs']
        Bj=TP.Bpart(al,be,F,g,[[0,1,2]])
        if which=='joint': return (F['rhs']-Bj)/F['rhs']
        return (F['rhs']-torch.minimum(Bp,Bj))/F['rhs']
    return fun
for g in gs:
    out=[]
    for which in ['AH','chain','joint','min']:
        rng=np.random.default_rng(77)
        x0s=seedlist(g,K,rng) if (nA==2 and th is None) else None
        b,_=run(mk(which),nA,g,th,K,int(1000*g)+3,x0s=x0s,iters=400)
        out.append('%s %.2e'%(which,b))
    print('TABLE n',nA+1,'g',g,'th',th,' | '.join(out),flush=True)
