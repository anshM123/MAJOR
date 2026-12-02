import numpy as np, sys
sys.path.insert(0,'.')
from core import *
from scipy.optimize import minimize
def unpack(p):
    p=p[:36]+1j*p[36:]
    M=[p[9*k:9*k+9].reshape(3,3) for k in range(4)]
    return [X/np.linalg.norm(X) for X in M]
def pdslack(U0,U1,V0,V1):
    f0,f1,f2,f12=fs(U0,V1,U1,V0)
    gas=(f0-f1+f2-f12)/4; gsa=(f0+f1-f2-f12)/4; gaa=(f0-f1-f2+f12)/4
    return rhs(U0,U1,V0,V1)-(2*t*abs(gas)+2*t*abs(gsa)+(4*t+4*t*t)*abs(gaa))
if __name__!="__main__": raise SystemExit
which=sys.argv[1]; starts=int(sys.argv[2]); rng=np.random.default_rng(int(sys.argv[3]))
f={'ah':ahslack,'h':hslack,'pd':pdslack}[which]
best=9;bp=None
for k in range(starts):
    r=minimize(lambda p:f(*unpack(p)),rng.standard_normal(72),method='L-BFGS-B',options={'maxiter':3000})
    if r.fun<best: best=r.fun;bp=r.x
print(which,'min slack',best)
np.save('best_%s.npy'%which,bp)
