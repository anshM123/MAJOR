# From a rank-1 slice corner with negative lambda_min(G), build genuine rank-2 slice operators
# C_delta = x1 y1^dag + delta x2 y2^dag by Gauss-Newton on (x1,y1) (x2,y2 fixed), then evaluate CP.
import torch,sys,itertools
from cplib import *
n=int(sys.argv[1]); f=sys.argv[2]
x,y,s=torch.load(f); D=3**n
pairs=[J for J in itertools.combinations(range(n),2)]
def slice_res(C):
    Ct=C.reshape((3,)*(2*n)); return torch.cat([ptrace(Ct,J,n).reshape(-1) for J in pairs])
def res(v,x2,y2,delta):
    x1=torch.complex(v[:D],v[D:2*D]); y1=torch.complex(v[2*D:3*D],v[3*D:])
    r=slice_res(torch.outer(x1,y1.conj())+delta*torch.outer(x2,y2.conj())); return torch.cat([r.real,r.imag])
x1,x2=x[:,0]*s[0]**.5,x[:,1]; y1,y2=y[:,0]*s[0]**.5,y[:,1]
print('s',s.tolist())
G0=Gfast(x,y,n,iso=False); print('limit corner eigG',torch.linalg.eigvalsh(G0).tolist())
v=torch.cat([x1.real,x1.imag,y1.real,y1.imag])
for delta in [1e-3,1e-2,3e-2,0.1,0.2,0.3,0.5]:
    for it in range(30):
        r=res(v,x2,y2,delta)
        if r.norm()<1e-13: break
        Jm=torch.autograd.functional.jacobian(lambda w: res(w,x2,y2,delta),v)
        v=v-torch.linalg.lstsq(Jm,r.unsqueeze(1),driver='gelsd').solution.squeeze(1)
    x1n=torch.complex(v[:D],v[D:2*D]); y1n=torch.complex(v[2*D:3*D],v[3*D:])
    C=torch.outer(x1n,y1n.conj())+delta*torch.outer(x2,y2.conj())
    U,sv,Vh=torch.linalg.svd(C); xx=U[:,:2]; yy=Vh[:2].conj().T
    G=Gfast(xx,yy,n,iso=False); e=torch.linalg.eigvalsh(G)
    S=(C.abs()**2).sum(); Q=Dfun(C,n)+S
    print('delta',delta,'resid %.1e'%res(v,x2,y2,delta).norm().item(),'sv',[round(a,5) for a in sv[:3].tolist()],'eigG',[round(a,6) for a in e.tolist()],'SC: (2S-S1)/S=%.4f'%(Q/S).item(), flush=True)
    torch.save((xx,yy,sv[:2]),f'ift_{n}_{delta}.pt')
