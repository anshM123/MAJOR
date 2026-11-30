# Reduced extremal family at n=2: D_k = |a_k><a_k| (x) b_k d_k^dag, a1 _|_ a2, <d_k,b_k>=zeta_k, s1 zeta1 + s2 zeta2 = 0.
# h1=(1+eta)/3, g1=(1+kappa)/3, 3 m1 = <b1,b2><d2,d1>... (sign/conj handled numerically) + 2 sqrt(eta kappa).
# Maximise lambda_max(P) over unit b1,b2,d1,d2 in C^dim with the zeta constraints; compare with full search.
import numpy as np, sys
from scipy.optimize import minimize
def lam(eta,kap,m):
    return ((2+eta+kap)/3+np.sqrt(((eta-kap)/3)**2+4*abs(m)**2))/2
def run(rho,kap,dim=3,trials=30,seed=0):
    eta=kap*rho**2; z1=np.sqrt(3*eta); z2=-z1/rho
    rng=np.random.default_rng(seed); best=-1
    def unpack(p):
        v=(p[:4*dim]+1j*p[4*dim:]).reshape(4,dim); v=v/np.linalg.norm(v,axis=1,keepdims=True); return v
    def obj(p):
        b1,b2,d1,d2=unpack(p)
        m=(np.vdot(b2,b1)*np.vdot(d1,d2)-2*np.conj(z1)*z2/3)/3   # <P1D1,P1D2>: (1/3)(<B1,B2>-z1* z2/3) -(1/3)(z1* z2/3)
        pen=abs(np.vdot(d1,b1)-z1)**2+abs(np.vdot(d2,b2)-z2)**2
        return -lam(eta,kap,m)+1e4*pen
    for t in range(trials):
        r=minimize(obj,rng.standard_normal(8*dim),method='BFGS',options={'gtol':1e-12,'maxiter':5000})
        if -r.fun>best: best=-r.fun
    return best
if __name__=='__main__':
    for rho,kap in [(0.1,0.05),(0.5,0.05),(0.03,0.05),(0.1,0.3),(0.7,0.1),(0.03,0.3)]:
        print(rho,kap,[round(run(rho,kap,dim),6) for dim in (2,3,4)],flush=True)
