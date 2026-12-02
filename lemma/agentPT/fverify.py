# independent float verification for an explicit C (subset-sum W operator, partial-trace q, brute-force frames)
import numpy as np, itertools
from scipy.optimize import minimize
def fverify(C,n,d,s=0.4,r=0.6,starts=40):
    D=d**n; Uf,S_,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=C.conj().T@U; N=np.sum(abs(C)**2); mu=r**n/3
    print('rank',np.linalg.matrix_rank(C),'sv',np.round(S_[:3],6))
    def Wapply(Z):
        T=Z.reshape([d]*(2*n)); out=np.zeros(T.shape,dtype=complex)
        for J in itertools.product([0,1],repeat=n):
            perm=list(range(2*n))
            for j in range(n):
                if J[j]: perm[j],perm[n+j]=n+j,j
            out+=(-s)**sum(J)*np.transpose(T,perm)
        return out.reshape(Z.shape)
    vecs=[np.outer(U[:,c],W[:,e]) for c in range(2) for e in range(2)]; WV=[Wapply(v) for v in vecs]
    K=np.array([[np.vdot(vecs[a],WV[b]) for b in range(4)] for a in range(4)])
    def qd(C):
        T=C.reshape([d]*(2*n)); tot=0
        for J in itertools.product([0,1],repeat=n):
            Y_=T
            for i in reversed(range(n)):
                if J[i]: Y_=np.trace(Y_,axis1=i,axis2=i+Y_.ndim//2)
            tot+=(-s)**sum(J)*np.sum(abs(Y_)**2)
        return tot
    Fm=np.zeros((4,4))
    for c in range(2):
        for e in range(2): Fm[2*c+e,2*e+c]=1
    psim=np.array([0,1,-1,0])/np.sqrt(2); A=(psim@K@psim).real
    def Vof(x):
        H=np.array([[x[0],x[1]+1j*x[2]],[x[1]-1j*x[2],x[3]]]); w,v=np.linalg.eigh(H); return v@np.diag(np.exp(1j*w))@v.conj().T
    def lhs(x):
        V=Vof(x); x0,x1=V[:,0],V[:,1]; tau=(np.kron(x0,x1)+np.kron(x1,x0))/np.sqrt(2)
        return sum((np.kron(v,v).conj()@K@np.kron(v,v)).real for v in (x0,x1))+(tau.conj()@K@tau).real/3
    rng=np.random.default_rng(0)
    best=max(-minimize(lambda x:-lhs(x),rng.standard_normal(4)*3,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-14,'maxiter':4000}).fun for _ in range(starts))
    print('q/muN Tr(KF)=%.10f partial-trace=%.10f'%(np.trace(K@Fm).real/mu/N,qd(C)/mu/N))
    print('max_frame [diag+tau/3]/muN=%.8f  A/muN=%.8f  PT slack=%.8f'%(best/mu/N,A/mu/N,(best-A)/mu/N))
