import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
sys.argv=[sys.argv[0],'2','1','0','0.9','N']
import t_part3 as T
from ovl import *
x=torch.load('cfg_amahF_fail_g0.90.pt'); g=0.9
al,be,u0,v0,u1,v1=build(x,g,1,None)
e0v=torch.tensor([1,0,0],dtype=CD)
def emb(v): return torch.kron(v,e0v)
U=u1.reshape(3,3); V=v1.reshape(3,3)
al2=emb(al); be2=emb(be); u12=torch.cat([emb(U[k]) for k in range(3)]); v12=torch.cat([emb(V[k]) for k in range(3)])
for nA,(a,b,u,v) in [(1,(al,be,u1,v1)),(2,(al2,be2,u12,v12))]:
    T.nA=nA
    F=frame(a,b,u,v,g,nA)
    print('nA',nA,'rhs',F['rhs'].item(),'lhs',F['lhs'].item(),[round(T.Bpart(a,b,F,g,P).item(),6) for P in T.PARTS])
