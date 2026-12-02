import numpy as np, sys
from scipy.optimize import minimize
exec(open('frame.py').read().split("def ket(")[0])
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
Wcache={}
def Wn(n):
    if n not in Wcache:
        Om=np.zeros(9);Om[[0,4,8]]=1; W1=np.eye(9)-s*np.outer(Om,Om)
        # vec C index: row multi-index then col multi-index; W acts per site on (row_j,col_j)
        D=3**n; M=np.ones((1,1))
        # build W^{⊗n} in (rows..., cols...) ordering
        W1t=W1.reshape(3,3,3,3)  # (r,c,r',c')
        T=np.ones([1]*0)
        full=np.einsum('abcd->abcd',W1t)
        op=None
        for j in range(n):
            op=W1t if op is None else np.multiply.outer(op,W1t)
        # op indices: (r1,c1,r1',c1',r2,c2,r2',c2',...) -> reorder to (r1..rn,c1..cn, r1'..rn',c1'..cn')
        idx=[]
        perm=[4*j for j in range(n)]+[4*j+1 for j in range(n)]+[4*j+2 for j in range(n)]+[4*j+3 for j in range(n)]
        Wcache[n]=op.transpose(perm).reshape(D*D,D*D)
    return Wcache[n]
def q_(C,n): v=C.reshape(-1); return (v.conj()@Wn(n)@v).real
def gap(C,n):
    mu=r**n/3; Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Sg=np.diag(S[:2]); Wp=Vh[:2].conj().T
    N=np.sum(abs(C)**2); q=q_(C,n)
    Ww=Wp@Sg; T=np.trace(Ww.conj().T@Lmap(U@U.conj().T,n)@Ww).real
    Ms=[U@sg@Sg@Wp.conj().T for sg in sig]; vs=[M.reshape(-1) for M in Ms]
    G=np.array([[ (vs[i].conj()@Wn(n)@vs[j]).real for j in range(3)] for i in range(3)]); G=(G+G.T)/2
    return (3*q-T+np.linalg.eigvalsh(G)[-1])/N/mu, q/N/mu, (T-np.linalg.eigvalsh(G)[-1])/N/mu
if __name__=='__main__':
    n=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2])); D=3**n
    # consistency check against brute-force min over frames
    C=(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))@(rng.standard_normal((2,D))+1j*rng.standard_normal((2,D)))
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=(Vh[:2].conj().T)*S[:2]
    bf=min(minimize(lambda p: qform(U@unitary(p),W@unitary(p),n,True),rng.standard_normal(4),method='Nelder-Mead').fun for _ in range(8))
    print('check min q\'/mu brute=%.6f fast=%.6f'%(bf/np.sum(abs(C)**2)/(r**n/3), gap(C,n)[2]),flush=True)
    def unpack(p):
        p=p[:4*D]+1j*p[4*D:]; return p[:2*D].reshape(D,2)@p[2*D:].reshape(2,D)
    worst=9
    for t in range(int(sys.argv[3])):
        res=minimize(lambda p: gap(unpack(p),n)[0],rng.standard_normal(8*D),method='L-BFGS-B',options={'maxiter':3000})
        g,R,m=gap(unpack(res.x),n); worst=min(worst,g)
        print('start %d gap=%.6f R/mu=%.5f minq\'/mu=%.5f'%(t,g,R,m),flush=True)
    print('WORST',worst)
