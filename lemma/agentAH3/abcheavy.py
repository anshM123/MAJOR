# max of sum_{j in act} (|zeta_j| - sqrt(E0E1)) / (sum_j D^j D^j + c D^ABC D^ABC)  with ABC fraction >= f  (penalty)
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
from core import *
from adv import unpack
act=[int(c) for c in sys.argv[1]]; c=float(sys.argv[2]); f=float(sys.argv[3]); d=int(sys.argv[4]); starts=int(sys.argv[5])
n=3; D=d**n; rng=np.random.default_rng(int(sys.argv[6]))
def obj(p):
    u0,u1,v0,v1=unpack(p,n,d,None)
    zeta,E0,E1=frame_quantities(u0,u1,v0,v1)
    lhs=sum(zeta[(j,)].abs()-sqrtp(E0[(j,)]*E1[(j,)]) for j in act)
    DU=Dcomp(u0,u1); DV=Dcomp(v0,v1)
    R=sum(sqrtp(DU[(j,)])*sqrtp(DV[(j,)]) for j in act)+c*sqrtp(DU[(0,1,2)])*sqrtp(DV[(0,1,2)])
    fu=DU[(0,1,2)]/wedge2(u0,u1); fv=DV[(0,1,2)]/wedge2(v0,v1)
    pen=torch.clamp(f-fu,min=0)**2+torch.clamp(f-fv,min=0)**2
    return lhs/(R+1e-12)-100*pen, lhs/(R+1e-12), fu, fv
best=-9
for s in range(starts):
    def fg(x):
        p=torch.tensor(x,requires_grad=True); r=obj(p)[0]; (-r).backward(); return -r.item(),p.grad.numpy().copy()
    res=minimize(fg,rng.standard_normal(8*D),jac=True,method='L-BFGS-B',options={'maxiter':3000})
    o=obj(torch.tensor(res.x))
    print('start',s,'ratio %.6f fu %.3f fv %.3f'%(o[1].item(),o[2].item(),o[3].item()),flush=True)
    if o[1].item()>best and o[2]>=f-1e-3 and o[3]>=f-1e-3: best=o[1].item(); np.save('abch_%s_%s_%s.npy'%(sys.argv[1],c,f),res.x)
print('BEST',best)
