import numpy as np,sys
sys.path.insert(0,'.')
from core import fs
from scipy.optimize import minimize
rng=np.random.default_rng(int(sys.argv[1])); starts=int(sys.argv[2])
def P1slack(p):
    q=p[:36]+1j*p[36:]; U0,U1,V0,V1=[q[9*k:9*k+9].reshape(3,3) for k in range(4)]
    f0,f1,f2,f12=fs(U0,V1,U1,V0); w1=f0-f1
    E=[]
    for U,V in [(U0,V0),(U1,V1)]:
        g=fs(U,V,U,V); E.append((g[0]-g[1]).real)
    # D_{U,1}^2 = 1/2 <u0u1|(I-F1)(I+F2)|u0u1> = 1/2 (h0 - h1 + h2 - h12)
    def D1(X,Y):
        h=fs(X,Y,X,Y); return np.sqrt(max(0.5*(h[0]-h[1]+h[2]-h[3]).real,0))
    N=np.linalg.norm(q[:9])*np.linalg.norm(q[9:18])*np.linalg.norm(q[18:27])*np.linalg.norm(q[27:])
    return (D1(U0,U1)*D1(V0,V1)+np.sqrt(max(E[0],0)*max(E[1],0))-abs(w1))/N
best=9
for k in range(starts):
    r=minimize(P1slack,rng.standard_normal(72),method='L-BFGS-B',options={'maxiter':4000}); best=min(best,r.fun)
print('P1 min slack',best)
