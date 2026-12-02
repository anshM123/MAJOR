# Test TS: sum_j [ |T_j w_j|^2 - max_{k!=j} phi_k(w_j) ] <= 0,  w = n1 + i n2 isotropic, phi_k(w)=1/2(|T_k w|^2+|(T_k w).(T_k w)|)
# Also verify identity A3 = 3 - sum tau = 2 - 2|eps|^2 - sum|a|^2
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
n=int(sys.argv[1]); seed=int(sys.argv[2]); rng=np.random.default_rng(seed)
def frame(v):
    n1=v[:3]/torch.linalg.norm(v[:3]); n2=v[3:]-(v[3:]@n1)*n1; n2=n2/torch.linalg.norm(n2); return torch.complex(n1,n2)
def ts(p):
    psi=t_psi(p); Ts=[t_R(psi,j)[1:,1:].to(torch.complex128) for j in range(3)]
    tot=0
    for j in range(3):
        w=frame(p[32+6*j:38+6*j]); z=Ts[j]@w; lhs=(z.abs()**2).sum()
        ph=[]
        for k in range(3):
            if k==j: continue
            y=Ts[k]@w; ph.append(0.5*((y.abs()**2).sum()+torch.abs((y*y).sum())))
        tot=tot+lhs-torch.maximum(ph[0],ph[1])
    return tot
best=-9
for st in range(n):
    p=torch.tensor(rng.standard_normal(50),requires_grad=True)
    opt=torch.optim.LBFGS([p],max_iter=600,line_search_fn='strong_wolfe',tolerance_grad=1e-12,tolerance_change=1e-15)
    def cl():
        opt.zero_grad(); v=-ts(p); v.backward(); return v
    for _ in range(3): opt.step(cl)
    v=ts(p).item(); best=max(best,v); print(st,round(v,8),flush=True)
print('TS max',best)
# identity check
for t in range(3):
    p=torch.tensor(rng.standard_normal(41)); psi=t_psi(p).numpy(); U=psi.reshape(8,2)*np.sqrt(2)
    Y3=np.kron(np.kron(Y,Y),Y); eps=U[:,0]@Y3@U[:,1]
    tau=sum(np.sum(Rmat(psi,j)[1:,1:]**2) for j in range(3)); aa=sum(np.sum(Rmat(psi,j)[1:,0]**2) for j in range(3))
    print('identity err', (3-tau)-(2-2*abs(eps)**2-aa))
