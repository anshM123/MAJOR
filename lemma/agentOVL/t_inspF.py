import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
sys.argv=[sys.argv[0],'1','1','prod']+sys.argv[1:]
from t_amahF import *
np.set_printoptions(precision=4,suppress=True,linewidth=160)
g=float(sys.argv[4]); seeds=int(sys.argv[5])
for sd in range(seeds):
    b,x=run(fun,1,g,None,1,sd)
    al,be,u0,v0,u1,v1=build(x,g,1,None)
    B,F=Bparts(al,be,u1,v1,g,1)
    print('seed',sd,'slack %.2e'%b,'B %.4f lhs %.4f rhs %.4f e0 %.4f e1 %.4f eps %.4f DU %.4f DV %.4f'%(B,F['lhs'],F['rhs'],F['e0'],F['e1'],F['eps'],F['DU2']**.5,F['DV2']**.5))
    print('  |zN|',sabs(F['zN']).detach().numpy(),' |zC|',sabs(F['zC']).detach().numpy())
    U=F['U'];V=F['V']
    print('  norms U',[round(torch.linalg.vector_norm(U[k]).item(),4) for k in range(3)],' V',[round(torch.linalg.vector_norm(V[k]).item(),4) for k in range(3)])
    print('  <al,U_k>',[round(torch.vdot(al,U[k]).abs().item(),4) for k in range(3)],' <be,V_k>',[round(torch.vdot(be,V[k]).abs().item(),4) for k in range(3)], '|<al,be>|',torch.vdot(al,be).abs().item())
