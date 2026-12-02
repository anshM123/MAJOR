import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools
from scipy.optimize import minimize
from ptlib import s, r
fn=sys.argv[1]; n=int(sys.argv[2]); d=int(sys.argv[3]); D=d**n
if fn.endswith('.npz'):
    Z=np.load(fn,allow_pickle=True); f=lambda k: Z[k].astype(float)
    X=np.stack([f('x0r')+1j*f('x0i'),f('x1r')+1j*f('x1i')],1); Y=np.stack([f('y0r')+1j*f('y0i'),f('y1r')+1j*f('y1i')],1)
    X=X/np.linalg.norm(X,axis=0); Y=Y*np.array([np.linalg.norm(Z['x0r'].astype(float)+1j*Z['x0i'].astype(float)),np.linalg.norm(Z['x1r'].astype(float)+1j*Z['x1i'].astype(float))])
    Y=Y/np.abs(Y).max()
else:
    p=np.load(fn); z=p[:4*D]+1j*p[4*D:]; X=z[:2*D].reshape(D,2); Y=z[2*D:].reshape(D,2)
C=X@Y.conj().T
sv=np.linalg.svd(C,compute_uv=False); print('singular values',sv[:4])
Uf,S_,Vh=np.linalg.svd(C); U=Uf[:,:2]; W=C.conj().T@U   # C = U W^dag
print('recon err',np.abs(U@W.conj().T-C).max(), 'U iso',np.abs(U.conj().T@U-np.eye(2)).max())
N=np.sum(abs(C)**2); mu=r**n/3
# independent W-operator: sum over subsets J of (-s)^|J| Swap_J
def Wapply(Z):
    T=Z.reshape([d]*(2*n)); out=np.zeros_like(T)
    for J in itertools.product([0,1],repeat=n):
        perm=list(range(2*n))
        for j in range(n):
            if J[j]: perm[j],perm[n+j]=n+j,j
        out+=(-s)**sum(J)*np.transpose(T,perm)
    return out.reshape(Z.shape)
vecs=[np.outer(U[:,c],W[:,e]) for c in range(2) for e in range(2)]
WV=[Wapply(v) for v in vecs]
K=np.array([[np.vdot(vecs[a],WV[b]) for b in range(4)] for a in range(4)])
print('K herm err',np.abs(K-K.conj().T).max(), 'K eig',np.linalg.eigvalsh((K+K.conj().T)/2)/mu/N)
# q from partial-trace definition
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
q1=np.trace(K@Fm).real; q2=qd(C)
print('q/muN: Tr(KF)=%.10f  partial-trace def=%.10f'%(q1/mu/N,q2/mu/N))
psim=np.array([0,1,-1,0])/np.sqrt(2); A=(psim@K@psim).real
def Vof(x):
    H=np.array([[x[0],x[1]+1j*x[2]],[x[1]-1j*x[2],x[3]]]); w,v=np.linalg.eigh(H); return v@np.diag(np.exp(1j*w))@v.conj().T
def ptlhs(x):
    V=Vof(x); x0,x1=V[:,0],V[:,1]
    tau=(np.kron(x0,x1)+np.kron(x1,x0))/np.sqrt(2)
    val=sum((np.kron(v,v).conj()@K@np.kron(v,v)).real for v in (x0,x1))+(tau.conj()@K@tau).real/3
    return val
rng=np.random.default_rng(0)
best=max(-minimize(lambda x:-ptlhs(x),rng.standard_normal(4)*3,method='Nelder-Mead',options={'xatol':1e-10,'fatol':1e-14,'maxiter':4000}).fun for _ in range(60))
print('max_frame LHS/muN=%.8f   A/muN=%.8f   PT slack (LHS-A)/muN=%.8f'%(best/mu/N,A/mu/N,(best-A)/mu/N))
