# AMAH-l1 conjecture at m sites: sum_k sum_{S!=0}|z_S(u0,u^k,v0,v^k)| <= t sum_k ||u0^u^k|| ||v0^v^k|| + sqrt(e0 sum_{kl} e(u^k,v^l))
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentOVL")
from ovl import *
torch.set_num_threads(1)
m=int(sys.argv[1]); K=int(sys.argv[2]); starts=int(sys.argv[3]); D=3**m
rng=np.random.default_rng(int(sys.argv[4]))
def ee(x,y):
    if m==1: return t*wed2(x,y)
    return eA(x,y,m)
def f(p):
    u0=cvec(p[:2*D]); v0=cvec(p[2*D:4*D])
    us=[torch.complex(p[4*D+2*k*D:4*D+2*k*D+D],p[4*D+2*k*D+D:4*D+2*k*D+2*D]) for k in range(K)]
    o=4*D+2*K*D
    vs=[torch.complex(p[o+2*k*D:o+2*k*D+D],p[o+2*k*D+D:o+2*k*D+2*D]) for k in range(K)]
    L=0
    for k in range(K):
        zs,_,_,_,_=quantities(u0,us[k],v0,vs[k],m)
        L=L+sabs(zs).sum()
    Dl1=sum(torch.sqrt(wed2(u0,us[k])*wed2(v0,vs[k])+1e-30) for k in range(K))
    e0=ee(u0,v0); E=sum(ee(us[k],vs[l]) for k in range(K) for l in range(K))
    R=t*Dl1+torch.sqrt(torch.clamp(e0*E,min=0)+1e-30)
    return (R-L)/R
best=9
for s in range(starts):
    val,xx=minimize(f,rng.standard_normal(4*D+4*K*D),iters=500)
    if val<best: best=val; x=xx
print('AMAH-l1 m',m,'K',K,'min rel slack %.3e'%best)
if len(sys.argv)>5:
    p=x
    u0=cvec(p[:2*D]); v0=cvec(p[2*D:4*D])
    us=[torch.complex(p[4*D+2*k*D:4*D+2*k*D+D],p[4*D+2*k*D+D:4*D+2*k*D+2*D]) for k in range(K)]
    o=4*D+2*K*D
    vs=[torch.complex(p[o+2*k*D:o+2*k*D+D],p[o+2*k*D+D:o+2*k*D+2*D]) for k in range(K)]
    np.set_printoptions(precision=3,suppress=True)
    print('u0',u0.detach().numpy(),'v0',v0.detach().numpy())
    for k in range(K): print('u%d'%k,us[k].detach().numpy(),'v%d'%k,vs[k].detach().numpy())
