# GEOM per-site: g_0(U,V) >= 2 sqrt(F_U F_V) - 4 sqrt(t_U t_V), adversarial with FIXED principal angles (th0,th1) between span U and span V
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from tpol import *
from scipy.optimize import minimize
th0=float(sys.argv[1]); th1=float(sys.argv[2]); n=int(sys.argv[3]); seed=int(sys.argv[4]); mode=sys.argv[5] if len(sys.argv)>5 else 'geom'
rng=np.random.default_rng(seed)
def frames(x):
    U=frame(x[:32]); M=torch.complex(x[32:48].reshape(8,2),x[48:64].reshape(8,2))
    M=M-U@(U.conj().T@M); W,_=torch.linalg.qr(M)
    c=torch.tensor([np.cos(th0),np.cos(th1)],dtype=cd); s=torch.tensor([np.sin(th0),np.sin(th1)],dtype=cd)
    return U, U*c+W*s
def obj_t(x):
    U,V=frames(x); pu=psi_of(U); pv=psi_of(V)
    if mode=='geom':
        lu=lams(pu,0); lv=lams(pv,0); F=lu.sum()**2; Fp=lv.sum()**2; t=(lu**2).sum(); tp=(lv**2).sum()
        return VA(Amat(x[64:72]),rho(pu,0),rho(pv,0))-2*torch.sqrt(F*Fp+1e-15)+4*torch.sqrt(t*tp+1e-15)
    DU,XU=comps(pu); DV,XV=comps(pv)
    return sum(VA(Amat(x[64+8*j:72+8*j]),rho(pu,j),rho(pv,j)) for j in range(3))+2*DU@DV-6*XU*XV
def f(x):
    xt=torch.tensor(x,requires_grad=True); v=obj_t(xt); v.backward(); return v.item(), xt.grad.numpy()
best=9
for st in range(n):
    x0=rng.standard_normal(88); x0[64:88]=np.tile(np.r_[1,0,0,1,0,0,0,0],3)+0.3*rng.standard_normal(24)
    r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000}); best=min(best,r.fun)
print('%s th=(%.3f,%.3f) min %.3e'%(mode,th0,th1,best),flush=True)
