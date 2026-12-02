# is min_q F(theta rho_j^+q, rho_j^-q) = F(rho_jL, rho~_jL) ?  (would make RS <=> QI)
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rslib import *
from scipy.optimize import minimize
def Fq(a,b): return 0.5*(1+a@b+np.sqrt(max(0,1-a@a))*np.sqrt(max(0,1-b@b)))
rng=np.random.default_rng(7); worst=0; low=9
for t in range(60):
    U=rand_frame(rng); psi=psi_of(*U)
    for j in range(3):
        R=Rmat(psi,j); a=R[1:,0]; T=R[1:,1:]
        f=lambda v: Fq(-(a+T@v/np.linalg.norm(v)), a-T@v/np.linalg.norm(v))
        best=min(minimize(f,rng.standard_normal(3),method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-14,'maxiter':4000}).fun for _ in range(4))
        l=wootters_lams(rho_jL(psi,j)); Fr=l.sum()**2
        worst=max(worst,abs(best-Fr)); low=min(low,best-Fr)
print('max |min_q F(theta rho+,rho-) - F(rho,rho~)| =',worst,'  min difference',low)
