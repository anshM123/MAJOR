# AMAH with fixed swapped products p,p' (words given), anchors free; also variant with entangled p,p' fixed random
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
n=int(sys.argv[1]); w1=[int(c) for c in sys.argv[2]]; w2=[int(c) for c in sys.argv[3]]; rng=np.random.default_rng(int(sys.argv[4])); starts=int(sys.argv[5]); D=3**n
p=ket(w1); pp=ket(w2)
U=[p/np.sqrt(2),pp/np.sqrt(2)]; V=[pp/np.sqrt(2),p/np.sqrt(2)]
E1=sum(sectors(Fvals(U[k],V[l],U[k],V[l],n),n)[1:].sum().real for k in range(2) for l in range(2))
def parts(x):
    u0=cvec(x[:2*D]); v0=cvec(x[2*D:4*D])
    zabs=sum(sabs(sectors(Fvals(u0,V[k],U[k],v0,n),n)[1:]).sum() for k in range(2))
    e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real
    a=sum(torch.vdot(U[k],U[k]).real-torch.vdot(u0,U[k]).abs()**2 for k in range(2))
    b=sum(torch.vdot(V[k],V[k]).real-torch.vdot(v0,V[k]).abs()**2 for k in range(2))
    return zabs,e0,a,b
def f(x):
    zabs,e0,a,b=parts(x)
    rhs=t*torch.sqrt(torch.clamp(a*b,min=0)+1e-30)+torch.sqrt(torch.clamp(e0*E1,min=0)+1e-30)
    return (rhs-zabs)/rhs
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D),iters=800)
    if val<best: best=val; bx=x
print(sys.argv[2:4],'best rel',best,[q.item() for q in parts(bx)],'E1',E1.item())
