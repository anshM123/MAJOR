# max over planes V and unit w_i in (rest_i) of sum_i <w_i|Tr_i P_V|w_i>  ( = sum_i lambda_max(Tr_i P_V) at optimum )
import sys,numpy as np
from scipy.optimize import minimize
d,k,starts=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); N=d**k; M=d**(k-1)
rng=np.random.default_rng(0)
def val(x):
    z=x[:len(x)//2]+1j*x[len(x)//2:]
    U=z[:2*N].reshape(N,2); Q,_=np.linalg.qr(U)
    tot=0
    for i in range(k):
        w=z[2*N+i*M:2*N+(i+1)*M]; w=w/np.linalg.norm(w)
        T=Q.reshape((d,)*k+(2,)); T=np.moveaxis(T,i,0).reshape(d,M,2)   # copy i first
        v=np.einsum('m,amr->ar',w.conj(),T); tot+=np.vdot(v,v).real
    return -tot
best=0
for s in range(starts):
    x0=rng.standard_normal(2*(2*N+k*M))
    r=minimize(val,x0,method='L-BFGS-B',options={'maxiter':20000})
    best=max(best,-r.fun)
print(d,k,'max sum_i lmax(Tr_i P) =',best,' k+1 =',k+1)
