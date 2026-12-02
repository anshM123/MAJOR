# explicit counterexample to the joint chain: restrict to v1 = b(x)y, u1 2-letter, nA=1, real vectors
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
sys.argv=[sys.argv[0],'1','1','0','0.5','N']
import t_part3 as TP
TP.nA=1
torch.set_num_threads(1)
g=0.9; s=np.sqrt(1-g*g)
b=torch.tensor([g,s,0],dtype=CD)
def mk(p):
    al=cvec(torch.cat([p[0:3],0*p[0:3]])); be=cvec(torch.cat([p[3:6],0*p[3:6]]))
    y=torch.complex(p[6:9],0*p[6:9]); ua=torch.complex(p[9:12],0*p[9:12]); ue=torch.complex(p[12:15],0*p[12:15])
    u1=torch.cat([ua,ue,torch.zeros(3,dtype=CD)]); u1=u1/torch.linalg.vector_norm(u1)
    v1=torch.kron(b,y); v1=v1/torch.linalg.vector_norm(v1)
    return al,be,u1,v1
def f(p):
    al,be,u1,v1=mk(p); F=frame(al,be,u1,v1,g,1)
    B=TP.Bpart(al,be,F,g,[[0,1,2]]); return (F['rhs']-B)/F['rhs']
rng=np.random.default_rng(0); best=9
for st in range(8):
    val,x=minimize(f,rng.standard_normal(15),iters=500)
    if val<best: best=val; bx=x
print('joint slack restricted family (v1=b(x)y, real):',best)
al,be,u1,v1=mk(bx); F=frame(al,be,u1,v1,g,1)
np.set_printoptions(precision=4,suppress=True)
print('alpha',al.real.numpy(),'beta',be.real.numpy()); print('u1',u1.real.numpy().reshape(3,3)); print('v1',v1.real.numpy().reshape(3,3))
print('lhs',F['lhs'].item(),'rhs',F['rhs'].item(),'joint B',TP.Bpart(al,be,F,g,[[0,1,2]]).item(),'sep B',TP.Bpart(al,be,F,g,[[0],[1],[2]]).item())
torch.save(bx,'cfg_jointcx.pt')
