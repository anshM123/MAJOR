# Closed form for jointly Bell-diagonal pairs (homogeneous form of g):
#   inf_{A in SL2} 4Tr[(1xA)rho(1xA)^+ (1 x sig_L - sig)] = 2 s s' - 4 max_m mu^T P_m nu,  rho=sum mu_i|Phi_i><Phi_i|, sig=sum nu_i|Phi_i><Phi_i|
# and hence GEOM for such pairs (lambda=mu, lambda'=nu are the Wootters numbers).
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(2)
I2=np.eye(2); PA=[np.eye(2),np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1.,-1])]
phi=np.array([1,0,0,1])/np.sqrt(2); bell=[np.kron(I2,P)@phi for P in PA]
Pm=[np.array([[abs(0.5*np.trace(PA[k]@PA[m]@PA[i]))**2 for i in range(4)] for k in range(4)]) for m in range(4)]
def redL(r): return np.einsum('ajak->jk', r.reshape(2,2,2,2))
def val(A,r,s):
    B=np.kron(I2,A); return 4*np.real(np.trace(B@r@B.conj().T@(np.kron(I2,redL(s))-s)))
err=0; geom=9
for it in range(40):
    mu=rng.random(4)**2; nu=rng.random(4)**2
    r=sum(mu[i]*np.outer(bell[i],bell[i].conj()) for i in range(4)); s=sum(nu[i]*np.outer(bell[i],bell[i].conj()) for i in range(4))
    best=9
    for _ in range(6):
        f=lambda p: val((lambda M: M/np.sqrt(np.linalg.det(M)))((p[:4]+1j*p[4:]).reshape(2,2)),r,s)
        best=min(best,minimize(f,rng.standard_normal(8),method='BFGS').fun)
    cf=2*mu.sum()*nu.sum()-4*max(mu@Pm[m]@nu for m in range(4))
    err=max(err,abs(best-cf)); geom=min(geom,cf-(2*mu.sum()*nu.sum()-4*np.linalg.norm(mu)*np.linalg.norm(nu)))
print('Bell-pair closed form max err %.2e ; GEOM slack min %.3e'%(err,geom))
