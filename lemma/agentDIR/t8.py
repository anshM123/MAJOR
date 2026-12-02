import numpy as np, sys
from scipy.optimize import minimize
exec(open('fast.py').read().split("if __name__")[0])
n=int(sys.argv[1]); D=3**n; rng=np.random.default_rng(int(sys.argv[2])); mu=r**n/3
def blockop(U):
    A=[[Lmap(np.outer(U[:,b],U[:,a].conj()),n) for a in range(2)] for b in range(2)]  # q = sum_ab <w_b|A[b][a]|w_a>
    X=np.block([[A[0][0],A[0][1]],[A[1][0],A[1][1]]])
    LP=Lmap(U@U.conj().T,n)
    return X, np.kron(np.eye(2),LP)
def f(p):
    p=p[:2*D]+1j*p[2*D:]; U,_=np.linalg.qr(p.reshape(D,2))
    X,Y=blockop(U); return np.linalg.eigvalsh(8*X-Y)[0]/mu
# sanity: q via block equals q_
U,_=np.linalg.qr(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))); W=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))
X,Y=blockop(U); w=np.concatenate([W[:,0],W[:,1]]); C=U@W.conj().T
print('check q', (w.conj()@X@w).real, q_(C,n))
worst=9
for t in range(int(sys.argv[3])):
    res=minimize(f,rng.standard_normal(4*D),method='L-BFGS-B',options={'maxiter':3000})
    worst=min(worst,res.fun); print('start',t,'min eig(8X - I⊗L(P_U))/mu = %.6f'%res.fun,flush=True)
print('WORST',worst)
