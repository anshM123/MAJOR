import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from adv import *
np.set_printoptions(precision=4,suppress=True,linewidth=160)
nA=int(sys.argv[1]); g=float(sys.argv[2]); th=None if sys.argv[3]=='N' else float(sys.argv[3]); seeds=int(sys.argv[4])
def fun(al,be,u1,v1,g,nA):
    F=frame(al,be,u1,v1,g,nA); return (F['rhs']-F['lhs'])/F['rhs']
for sd in range(seeds):
    b,x=run(fun,nA,g,th,1,sd)
    al,be,u0,v0,u1,v1=build(x,g,nA,th)
    F=frame(al,be,u1,v1,g,nA)
    print('seed',sd,'slack %.2e'%b,'lhs %.4f rhs %.4f e0 %.4f e1 %.4f eps %.4f DU %.4f DV %.4f tDD %.4f'%(F['lhs'],F['rhs'],F['e0'],F['e1'],F['eps'],F['DU2']**.5,F['DV2']**.5,t*(F['DU2']*F['DV2'])**.5))
    print('  |zN|',sabs(F['zN']).detach().numpy(),' |zC|',sabs(F['zC']).detach().numpy())
    print('  norms U',[torch.linalg.vector_norm(F['U'][k]).item() for k in range(3)],' V',[torch.linalg.vector_norm(F['V'][k]).item() for k in range(3)])
    print('  al',al.detach().numpy(),' be',be.detach().numpy())
