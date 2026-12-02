import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(9)
def parts(C):
    T=C.reshape(3,3,3,3); t1=np.einsum('aiaj->ij',T); t2=np.einsum('iaja->ij',T)
    return np.sum(abs(t1)**2), np.sum(abs(t2)**2), abs(np.trace(C))**2
def unpack(p):
    p=p[:36]+1j*p[36:]; return p[:18].reshape(9,2)@p[18:].reshape(2,9)
def L1slack(p):
    C=unpack(p); a,b,T=parts(C); sv=np.linalg.svd(C,compute_uv=False); N=np.sum(abs(C)**2); nuc=sv[0]+sv[1]
    return (N+0.5*(nuc**2+T)-a-b)/N
def SVslack(p,s):
    C=unpack(p); a,b,T=parts(C); sv=np.linalg.svd(C,compute_uv=False); N=np.sum(abs(C)**2)
    q=N-s*(a+b)+s*s*T
    return (q-((1-s)**2*(sv[0]**2+sv[1]**2)-2*s*(1-s)*sv[0]*sv[1]))/N
print('L1 min slack:',min(minimize(L1slack,rng.standard_normal(72),method='L-BFGS-B').fun for _ in range(40)))
for s in [0.2,1/3,0.4,0.45,0.5]:
    print('SV2 s=%.3f min slack:'%s,min(minimize(lambda p:SVslack(p,s),rng.standard_normal(72),method='L-BFGS-B').fun for _ in range(30)))
