import numpy as np
from scipy.optimize import minimize
rng=np.random.default_rng(3)
sy=np.array([[0,-1j],[1j,0]]); J=np.kron(sy,sy)
def g(P):
    Pt=J@P.conj()@J; s=np.linalg.eigh(P); Ph=s[1]@np.diag(np.sqrt(np.clip(s[0],0,None)))@s[1].conj().T
    r=np.sort(np.sqrt(np.clip(np.linalg.eigvals(Ph@Pt@Ph).real,0,None)))[::-1]
    return r[1]+r[2]+r[3]-r[0]
def PT(P):  # partial transpose on second qubit, basis |ab>
    T=P.reshape(2,2,2,2); return T.transpose(0,3,2,1).reshape(4,4)
def infdet(P):
    PG=PT(P); best=1e9
    def f(p):
        M=(p[:4]+1j*p[4:]).reshape(2,2); d=np.linalg.det(M)
        if abs(d)<1e-9: return 1e6
        M=M/np.sqrt(abs(d)); v=M.reshape(-1); return (v.conj()@PG@v).real
    for _ in range(30):
        r=minimize(f,rng.standard_normal(8),method='Nelder-Mead',options={'maxiter':6000,'xatol':1e-10,'fatol':1e-12}); best=min(best,r.fun)
    return best
for k in range(8):
    A=rng.standard_normal((4,4))+1j*rng.standard_normal((4,4))
    if k%2: A=A[:, :2]@A[:2,:]   # low-rank variety
    P=A@A.conj().T
    print('g=%.6f  inf=%.6f'%(g(P),infdet(P)))
