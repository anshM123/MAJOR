import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
# simple structured candidate at m=1 (qutrit), K=2: u0=|0>, v0=|1>; family (x,y),(y,x)
def test(u0,v0,us,vs):
    L=0
    for k in range(len(us)):
        zs,_,_,_,_=quantities(u0,us[k],v0,vs[k],1); L+=sabs(zs).sum().item()
    Dl1=sum(np.sqrt(wed2(u0,us[k]).item()*wed2(v0,vs[k]).item()) for k in range(len(us)))
    e0=t*wed2(u0,v0).item(); E=sum(t*wed2(us[k],vs[l]).item() for k in range(len(us)) for l in range(len(us)))
    Dl2=np.sqrt(sum(wed2(u0,u).item() for u in us)*sum(wed2(v0,v).item() for v in vs))
    print('LHS %.6f  AMAH-l1 RHS %.6f  AMAH RHS %.6f'%(L,t*Dl1+np.sqrt(e0*E),t*Dl2+np.sqrt(e0*E)))
k=lambda *c: torch.tensor(c,dtype=CD)
u0=k(1,0,0); v0=k(0,1,0)
x=k(1,0,0); y=k(0,1,0)
test(u0,v0,[x,y],[y,x])
test(u0,v0,[k(1,0,0),k(0,1,0)],[k(0,1,0),k(1,0,0)])
