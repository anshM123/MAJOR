# adversarial: DIST  2 sum_j ||(rho_j - sig_j^{V_j})^{A_j}||^2 - [sum_j (D_j-D'_j)^2 - 3(X-X')^2] >= 0  (mode sum)
#              per-site j=0: 2||..||^2 - [(D_0-D'_0)^2 - (X-X')^2]   (mode site)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from tpol import *
from scipy.optimize import minimize
mode=sys.argv[1]; n=int(sys.argv[2]); seed=int(sys.argv[3]); rng=np.random.default_rng(seed)
def SU2(p):
    a=p/torch.linalg.norm(p); return torch.stack([torch.stack([torch.complex(a[0],a[3]),torch.complex(a[2],a[1])]),torch.stack([torch.complex(-a[2],a[1]),torch.complex(a[0],-a[3])])])
def dist2(r,s,a,v):
    A=Amat(a); V=SU2(v); B=torch.kron(I2,A); W=torch.kron(I2,V); Z=r-W@s@W.conj().T; M=B@Z@B.conj().T
    return (torch.abs(M)**2).sum()
def obj_t(x):
    U=frame(x[:32]); V=frame(x[32:64]); pu=psi_of(U); pv=psi_of(V)
    DU,XU=comps(pu); DV,XV=comps(pv)
    d=[dist2(rho(pu,j),rho(pv,j),x[64+12*j:72+12*j],x[72+12*j:76+12*j]) for j in range(3)]
    if mode=='sum': return 2*sum(d)-((DU-DV)**2).sum()+3*(XU-XV)**2
    return 2*d[0]-(DU[0]-DV[0])**2+(XU-XV)**2
def f(x):
    xt=torch.tensor(x,requires_grad=True); v=obj_t(xt); v.backward(); return v.item(), xt.grad.numpy()
best=9
for st in range(n):
    x0=rng.standard_normal(100)
    for j in range(3): x0[64+12*j:72+12*j]=np.r_[1,0,0,1,0,0,0,0]+0.3*rng.standard_normal(8)
    r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':4000})
    print(st,'%.3e'%r.fun,flush=True)
    if r.fun<best: best=r.fun; np.save('adv_dist_%s_%d.npy'%(mode,seed),r.x)
print(mode,'min',best)
