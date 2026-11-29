# max over planes span(f,g) and unit chi_i in rest_i of sum_i det Gram(<chi_i|f>, <chi_i|g>)
import numpy as np,sys
from scipy.optimize import minimize
d,k,starts=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); N=d**k; M=d**(k-1); rng=np.random.default_rng(int(sys.argv[4]) if len(sys.argv)>4 else 0)
def val(x):
    z=x[:len(x)//2]+1j*x[len(x)//2:]
    Q,_=np.linalg.qr(z[:2*N].reshape(N,2)); tot=0
    for i in range(k):
        w=z[2*N+i*M:2*N+(i+1)*M]; w=w/np.linalg.norm(w)
        T=np.moveaxis(Q.reshape((d,)*k+(2,)),i,0).reshape(d,M,2)
        B=np.einsum('m,amr->ar',w.conj(),T); G=B.conj().T@B
        tot+=np.linalg.det(G).real
    return -tot
best=0
for s in range(starts):
    r=minimize(val,rng.standard_normal(2*(2*N+k*M)),method='L-BFGS-B',options={'maxiter':20000})
    best=max(best,-r.fun)
print(d,k,'max sum_i det M_i =',best)
