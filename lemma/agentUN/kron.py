# n=2: complement block. K = N1 (x) I + I (x) N2, N1 = A B^dag, N2 = (B^dag A)^T. max ||s tau I - K|| over unit A,B
import numpy as np, sys
from scipy.optimize import minimize
d=int(sys.argv[1]); s=float(eval(sys.argv[2])); rng=np.random.default_rng(0)
def f(p):
    A=(p[:d*d]+1j*p[d*d:2*d*d]).reshape(d,d); B=(p[2*d*d:3*d*d]+1j*p[3*d*d:]).reshape(d,d)
    A/=np.linalg.norm(A); B/=np.linalg.norm(B)
    N1=A@B.conj().T; N2=(B.conj().T@A).T; tau=np.trace(N1); I=np.eye(d)
    K=np.kron(N1,I)+np.kron(I,N2)
    return -np.linalg.norm(s*tau*np.eye(d*d)-K,2)
best=0
for st in range(30):
    r=minimize(f,rng.normal(size=4*d*d),method='Nelder-Mead',options={'maxiter':20000,'xatol':1e-10,'fatol':1e-12})
    r=minimize(f,r.x,method='BFGS'); best=max(best,-r.fun)
print(d,s,'max ||s tau - K|| =',best)
