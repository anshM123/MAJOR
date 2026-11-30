# verify the PT identity used in sdp.py on random true data: G_sig = 2^-n Gram(u_kl, Pi_sig u_k'l') vs [sum_K mu Gam_K]^Gamma
import numpy as np, itertools
from sdp import P
rng=np.random.default_rng(0); n=3; D=3**n
vec=lambda: rng.standard_normal(D)+1j*rng.standard_normal(D)
x=[vec(),vec()]; y=[vec(),vec()]
Pi=np.eye(3).reshape(9)  # vec I
Pt=np.outer(Pi,Pi)/3      # trace-direction projector on vec(M3)
def sectorop(K):
    ops=[Pt if i in K else np.eye(9)-Pt for i in range(n)]
    O=ops[0]
    for o in ops[1:]: O=np.kron(O,o)
    return O
def vecop(M):  # interleave sites: (r1 c1)(r2 c2)...
    T=M.reshape((3,)*(2*n)); perm=[a for j in range(n) for a in (j,n+j)]
    return T.transpose(perm).reshape(-1)
X=[vecop(np.outer(x[k],y[l].conj())) for k in range(2) for l in range(2)]
subs=[K for r in range(n+1) for K in itertools.combinations(range(n),r)]
Gam={K:np.array([[np.vdot(X[a],sectorop(K)@X[b]) for b in range(4)] for a in range(4)]) for K in subs}
# vector picture
F=np.zeros((9,9))
for i in range(3):
    for j in range(3): F[i*3+j,j*3+i]=1
def u(k,l):
    T=np.multiply.outer(x[k].reshape((3,)*n),y[l].reshape((3,)*n)); perm=[a for j in range(n) for a in (j,n+j)]
    return T.transpose(perm).reshape(-1)
U=[u(k,l) for k in range(2) for l in range(2)]
err=0
for sig in itertools.product([1,-1],repeat=n):
    O=np.eye(1)
    for s_ in sig: O=np.kron(O,(np.eye(9)+s_*F)/2)
    Gs=np.array([[np.vdot(U[a],O@U[b]) for b in range(4)] for a in range(4)])
    M=sum(np.prod([1+3*sig[i] for i in K])*Gam[K] for K in subs)/2**n
    Mt=(P@M.reshape(16)).reshape(4,4)
    err=max(err,np.abs(Mt-Gs).max(), np.abs(Mt-Gs.conj()).max()*0+0)
    print(sig, np.abs(Mt-Gs).max(), np.abs(Mt-Gs.conj()).max(), np.abs(Mt-Gs.T).max())
