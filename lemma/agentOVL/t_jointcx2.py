import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
sys.argv=[sys.argv[0],'1','1','0','0.5','N']
import t_part3 as TP
import t_pchain as PC
TP.nA=1
g=0.9
x=torch.load('cfg_amahF_fail_g0.90.pt')
al,be,u0,v0,u1,v1=build(x,g,1,None)
r=lambda v: torch.complex(torch.round(v.real*1e3)/1e3,torch.round(v.imag*1e3)/1e3)
al,be,u1,v1=[r(v) for v in (al,be,u1,v1)]
al,be,u1,v1=[v/torch.linalg.vector_norm(v) for v in (al,be,u1,v1)]
F=frame(al,be,u1,v1,g,1)
Bj=TP.Bpart(al,be,F,g,[[0,1,2]]); Bp,_=PC.Bchain(al,be,u1,v1,g,1)
np.set_printoptions(precision=3,suppress=True,linewidth=200)
print('alpha',al.numpy()); print('beta',be.numpy()); print('u1 rows (a,e,r)',u1.numpy().reshape(3,3)); print('v1 rows (a,e,r)',v1.numpy().reshape(3,3))
print('LHS_n %.6f RHS_n %.6f  joint-chain bound %.6f (rel %.3e)  proof-chain bound %.6f (rel %.3e)'%(F['lhs'],F['rhs'],Bj,(F['rhs']-Bj)/F['rhs'],Bp,(F['rhs']-Bp)/F['rhs']))
