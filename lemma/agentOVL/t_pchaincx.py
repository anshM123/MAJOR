import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from seeds import *
from ovlproof import *
from adv import run
sys.argv=[sys.argv[0],'2','1','0','0.5','N']
import t_part3 as TP
import t_pchain as PC
TP.nA=2
g=0.98
rng=np.random.default_rng(9)
b,x=run(PC.fun,2,g,None,1,0,x0s=[o3(g)])
al,be,u0,v0,u1,v1=build(x,g,2,None)
torch.save(x,'cfg_pchaincx.pt')
F=frame(al,be,u1,v1,g,2); Bj=TP.Bpart(al,be,F,g,[[0,1,2]]); Bp,_=PC.Bchain(al,be,u1,v1,g,2)
print('opt: LHS %.6f RHS %.6f proof-chain %.6f (rel %.3e) joint %.6f (rel %.3e)'%(F['lhs'],F['rhs'],Bp,(F['rhs']-Bp)/F['rhs'],Bj,(F['rhs']-Bj)/F['rhs']))
# also the pure O3 seed itself
al,be,u0,v0,u1,v1=build(o3(g),g,2,None)
F=frame(al,be,u1,v1,g,2); Bj=TP.Bpart(al,be,F,g,[[0,1,2]]); Bp,_=PC.Bchain(al,be,u1,v1,g,2)
print('O3 seed at g: LHS %.6f RHS %.6f proof-chain %.6f joint %.6f'%(F['lhs'],F['rhs'],Bp,Bj))
for gg in [1.0,0.99,0.95,0.9,0.8,0.577]:
    al,be,u0,v0,u1,v1=build(o3(gg),gg,2,None)
    F=frame(al,be,u1,v1,gg,2); Bj=TP.Bpart(al,be,F,gg,[[0,1,2]]); Bp,_=PC.Bchain(al,be,u1,v1,gg,2)
    print(' O3(g=%.3f): LHS %.6f RHS %.6f proof-chain %.6f joint %.6f'%(gg,F['lhs'],F['rhs'],Bp,Bj))
