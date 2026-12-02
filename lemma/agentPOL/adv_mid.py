# adversarial: MID  exc(U,V) - (exc(U,U)+exc(V,V))/2 >= 0   (and per-site version)
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from tpol import *
from scipy.optimize import minimize
mode=sys.argv[1]; n=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
def obj_t(x):
    U=frame(x[:32]); V=frame(x[32:64]); pu=psi_of(U); pv=psi_of(V)
    DU,XU=comps(pu); DV,XV=comps(pv)
    gs=[VA(Amat(x[64+8*j:72+8*j]),rho(pu,j),rho(pv,j)) for j in range(3)]
    if mode=='exc': return sum(gs)+2*DU@DV-6*XU*XV
    if mode=='mid':
        return sum(gs)-0.5*sum(guu(pu,j)+guu(pv,j) for j in range(3)) - ((DU-DV)**2).sum()+3*(XU-XV)**2
    if mode=='site':  # per-site j=0
        return gs[0]-0.5*(guu(pu,0)+guu(pv,0))-(DU[0]-DV[0])**2+(XU-XV)**2
def f(x):
    xt=torch.tensor(x,requires_grad=True); v=obj_t(xt); v.backward(); return v.item(), xt.grad.numpy()
best=9
for st in range(n):
    x0=rng.standard_normal(88)
    try:
        r=minimize(f,x0,jac=True,method='L-BFGS-B',options={'maxiter':3000})
    except Exception as e:
        print('fail',e); continue
    best=min(best,r.fun); print(st,'%.3e'%r.fun,flush=True)
    if r.fun<=best: np.save('adv_%s_%d.npy'%(mode,int(sys.argv[3])),r.x)
print(mode,'min',best)
