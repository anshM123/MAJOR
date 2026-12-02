# is e(u,v) >= E_n |<p,u>|^2 |<q,v>|^2 for sitewise-orthogonal products p=|1^n>, q=|0^n>?
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentCASEE")
from core import *
n=int(sys.argv[1]); rng=np.random.default_rng(1); D=3**n; En=(1+t)**n-1
p=ket([1]*n); q=ket([0]*n)
def f(x):
    u=cvec(x[:2*D]); v=cvec(x[2*D:])
    e=sectors(Fvals(u,v,u,v,n),n)[1:].sum().real
    w=En*torch.vdot(p,u).abs()**2*torch.vdot(q,v).abs()**2
    return e-w
best=9
for s in range(8):
    val,x=minimize(f,rng.standard_normal(4*D),iters=300); best=min(best,val)
print('n',n,'min e - En|a|^2|b|^2 = %.3e'%best)
