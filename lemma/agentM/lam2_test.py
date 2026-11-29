# max over unit chi_i in (C^d)^{(x)(k-1)} of lambda_2( sum_i I_i (x) |chi_i><chi_i| )
import numpy as np,sys
from scipy.optimize import minimize
d,k,starts=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]); N=d**k; M=d**(k-1); rng=np.random.default_rng(0)
def ops(x):
    z=x[:len(x)//2]+1j*x[len(x)//2:]; S=np.zeros((N,N),complex)
    for i in range(k):
        w=z[i*M:(i+1)*M]; w=w/np.linalg.norm(w)
        P=np.kron(np.eye(d),np.outer(w,w.conj())).reshape((d,)+(d,)*(k-1)+(d,)+(d,)*(k-1))
        # move copy-0 axis to position i (rows and cols)
        P=np.moveaxis(P,[0,k],[i,k+i]); S+=P.reshape(N,N)
    return S
def f(x): ev=np.linalg.eigvalsh(ops(x)); return -ev[-2]
best=0
for s in range(starts):
    r=minimize(f,rng.standard_normal(2*k*M),method='L-BFGS-B'); r=minimize(f,r.x,method='Nelder-Mead',options={'maxiter':20000})
    best=max(best,-r.fun)
print(d,k,'max lambda2 =',best)
