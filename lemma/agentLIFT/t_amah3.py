import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentLIFT")
import numpy as np, torch
from aht import *
torch.set_num_threads(1)
exec(open('t_amah2.py').read().split('best=9')[0].split('torch.set_num_threads(1)')[1])
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*D+4*D*r),iters=1500)
    if val<best: best=val; bx=x
print('best smoothed',best)
torch.save(bx,'amah_min_%d_%d_%s.pt'%(n,r,sys.argv[3]))
u0,v0,U,V=unpack(bx)
z=[sectors(Fvals(u0,V[:,k],U[:,k],v0,n),n)[1:] for k in range(r)]
zabs=sum(zz.abs().sum() for zz in z).item()
e0=sectors(Fvals(u0,v0,u0,v0,n),n)[1:].sum().real.item()
E=np.array([[sectors(Fvals(U[:,k],V[:,l],U[:,k],V[:,l],n),n)[1:].sum().real.item() for l in range(r)] for k in range(r)])
rhs=t*np.sin(th)**2+np.sqrt(e0*E.sum())
print('exact slack',rhs-zabs,'rel',(rhs-zabs)/rhs)
print('e0',e0,'E matrix\n',np.round(E,5))
print('per-slice |z_S|',[np.round(zz.abs().detach().numpy(),5) for zz in z])
print('per-slice AH-type bound: t D_k D_k\' + sqrt(e0 e_kk)')
for k in range(r):
    Dk=np.sqrt(max((torch.vdot(U[:,k],U[:,k]).real-torch.vdot(u0,U[:,k]).abs()**2).item(),0)); Dk2=np.sqrt(max((torch.vdot(V[:,k],V[:,k]).real-torch.vdot(v0,V[:,k]).abs()**2).item(),0))
    print(k,'sum|z|',z[k].abs().sum().item(),'AH bound',t*Dk*Dk2+np.sqrt(e0*E[k,k]), 'norms',torch.vdot(U[:,k],U[:,k]).real.item(),torch.vdot(V[:,k],V[:,k]).real.item())
