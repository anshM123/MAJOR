# check: for qubits, C = (x1 x2^T - x2 x1^T) sy^{(x)n}  =>  sum_J (-1)^|J| ||Tr_J C||^2 = -||C||^2  (any x1,x2)
import numpy as np, itertools
rng=np.random.default_rng(1)
def ptr(C,J,n,d=2):
    T=C.reshape((d,)*(2*n)); keep=[i for i in range(n) if i not in J]
    for j in sorted(J,reverse=True):
        T=np.trace(T,axis1=j,axis2=j+T.ndim//2)
    m=d**len(keep); return T.reshape(m,m)
sy=np.array([[0,-1j],[1j,0]])
for n in [2,3,4,5]:
    x1=rng.normal(size=2**n)+1j*rng.normal(size=2**n); x2=rng.normal(size=2**n)+1j*rng.normal(size=2**n)
    S=sy
    for _ in range(n-1): S=np.kron(S,sy)
    C=(np.outer(x1,x2)-np.outer(x2,x1))@S
    tot=sum((-1)**k*np.linalg.norm(ptr(C,list(J),n))**2 for k in range(n+1) for J in itertools.combinations(range(n),k))
    print(n, tot, -np.linalg.norm(C)**2)
