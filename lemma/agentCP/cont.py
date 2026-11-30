# continuation in delta of the rank-2 slice family C = x1 y1^dag + delta x2 y2^dag (s1 normalised), Gauss-Newton on x1,y1 only
import torch,sys,itertools
from cplib import *
n=int(sys.argv[1]); f=sys.argv[2]; out=sys.argv[3]
x,y,s=torch.load(f); D=3**n
pairs=[J for J in itertools.combinations(range(n),2)]
def slice_res(C):
    Ct=C.reshape((3,)*(2*n)); return torch.cat([ptrace(Ct,J,n).reshape(-1) for J in pairs])
def res(v,x2,y2,delta):
    x1=torch.complex(v[:D],v[D:2*D]); y1=torch.complex(v[2*D:3*D],v[3*D:])
    r=slice_res(torch.outer(x1,y1.conj())+delta*torch.outer(x2,y2.conj())); return torch.cat([r.real,r.imag])
x1,x2=x[:,0],x[:,1]; y1,y2=y[:,0],y[:,1]
v=torch.cat([x1.real,x1.imag,y1.real,y1.imag]); res_list=[]
import numpy as np
for delta in np.concatenate([np.geomspace(1e-4,1e-2,5),np.linspace(0.02,1,50)]):
    for it in range(40):
        r=res(v,x2,y2,delta)
        if r.norm()<1e-13: break
        Jm=torch.autograd.functional.jacobian(lambda w: res(w,x2,y2,delta),v)
        v=v-torch.linalg.lstsq(Jm,r.unsqueeze(1),driver='gelsd').solution.squeeze(1)
    x1n=torch.complex(v[:D],v[D:2*D]); y1n=torch.complex(v[2*D:3*D],v[3*D:])
    C=torch.outer(x1n,y1n.conj())+delta*torch.outer(x2,y2.conj())
    U,sv,Vh=torch.linalg.svd(C); xx=U[:,:2]; yy=Vh[:2].conj().T
    e=torch.linalg.eigvalsh(Gfast(xx,yy,n,iso=False))
    print('delta %.4f'%delta,'resid %.1e'%res(v,x2,y2,delta).norm().item(),'s2/s1 %.4f'%(sv[1]/sv[0]).item(),'lmin %.6f'%e[0].item(),flush=True)
    res_list.append((delta,C.clone()))
torch.save(res_list,out)
