# exact-ish verification of a saved point: implied complex ratio c (C = D1 + c D2), slice residual, |gamma| to 15 digits
import torch,sys,itertools
from g1lib import *
n=int(sys.argv[1])
for f in sys.argv[2:]:
    d=torch.load(f); x,y=d['x'],d['y']; D1,D2=dyads(x,y)
    pairs=list(itertools.combinations(range(n),2))
    u1=torch.cat([ptr(D1,J,n).reshape(-1) for J in pairs]); u2=torch.cat([ptr(D2,J,n).reshape(-1) for J in pairs])
    c=-torch.vdot(u2,u1)/torch.vdot(u2,u2)
    C=D1+c*D2
    res=max((ptr(C,J,n).abs()**2).sum().item() for r in range(2,n+1) for J in itertools.combinations(range(n),r))
    g=Dform(D1,D2,n)
    print(f.split('/')[-1],'rho=|c|=%.12f arg c=%.4f  max_J ||Tr_J C||^2/|c|^2=%.2e  |gamma|=%.15f  |u1|=%.3e'%(abs(c.item()),torch.angle(c).item(),res/abs(c.item())**2,g.abs().item(),u1.norm().item()))
