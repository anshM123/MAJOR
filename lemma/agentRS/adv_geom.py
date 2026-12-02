# adversarial tests:  GEOM  g_j(U,V) >= 2 sqrt(F^U F^V) - 4 sqrt(t^U t^V)   (F=F(rho_jL,rho~_jL), t=Tr rho rho~)
#                     FOG   sum_j[2 sqrt(F^U F^V) - 4 sqrt(t^U t^V)] + 2 sum D_U D_V - 6 X_U X_V >= 0
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
from scipy.optimize import minimize
mode=sys.argv[1]; n=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
def frm(p):
    Z=(p[:16]+1j*p[16:32]).reshape(8,2); Q,_=np.linalg.qr(Z); return [Q[:,0],Q[:,1]]
def Ft(psi,j):
    l=wootters_lams(rho_jL(psi,j)); return l.sum()**2,(l**2).sum()
def obj(p):
    U=frm(p[:32]); V=frm(p[32:]); pu=psi_of(*U); pv=psi_of(*V)
    if mode=='geom':
        j=0; fu,tu=Ft(pu,j); fv,tv=Ft(pv,j); return gval_P(Pj(U,V,j))-(2*np.sqrt(fu*fv)-4*np.sqrt(tu*tv))
    DU,XU,_=comps(pu); DV,XV,_=comps(pv); s=0
    for j in range(3):
        fu,tu=Ft(pu,j); fv,tv=Ft(pv,j); s+=2*np.sqrt(fu*fv)-4*np.sqrt(tu*tv)
    return s+2*DU@DV-6*XU*XV
best=9
for st in range(n):
    r=minimize(obj,rng.standard_normal(64),method='L-BFGS-B',options={'maxiter':400})
    r=minimize(obj,r.x,method='Nelder-Mead',options={'maxiter':4000,'xatol':1e-10,'fatol':1e-12})
    best=min(best,r.fun); print(st,round(r.fun,9),flush=True)
print(mode,'min',best)
