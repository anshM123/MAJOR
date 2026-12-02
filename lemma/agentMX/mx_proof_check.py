# Check of the (MX) proof chain:  W = N + E, N = pinching of W in eigenbasis of W^*W.
#  (1) N N^* <= W^* W ; (2) E traceless, ||E||^2 <= ||W^0||^2 ;
#  (3) sum_k|<W_k,U_k>| <= sum_k|Tr(N_k^* U_k)| + sum_k ||E_k|| ||U_k^0||
#  (4) sum_k|Tr(N_k^*U_k)| <= ||M||_1 <= sqrt2 ||M||_2, M blocks N_l^* U_k ; ||M||_2^2 <= sum_kl ||W_l U_k||^2
import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
I2=np.eye(2)
tl=lambda X: X-np.trace(X)/2*I2
def split(W):
    ev,Q=np.linalg.eigh(W.conj().T@W)
    Wq=Q.conj().T@W@Q; N=Q@np.diag(np.diag(Wq))@Q.conj().T
    return N, W-N
def rnd(kind):
    Z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
    if kind==1: Z=np.outer(Z[0],Z[1].conj())               # rank one
    if kind==2: Z=tl(Z)                                    # traceless
    if kind==3: Z=np.array([[0,1],[0,0]])+1e-3*Z           # near nilpotent
    if kind==4: Z=I2+0.1*Z
    return Z*np.exp(rng.uniform(-3,3))
worst=dict(c1=9,c2=9,c3=9,c4=9,c5=9,mx=9)
for trial in range(20000):
    K=rng.integers(1,6)
    Us=[rnd(rng.integers(0,5)) for _ in range(K)]; Ws=[rnd(rng.integers(0,5)) for _ in range(K)]
    NE=[split(W) for W in Ws]
    for W,(N,E) in zip(Ws,NE):
        ev=np.linalg.eigvalsh(W.conj().T@W-N@N.conj().T); worst['c1']=min(worst['c1'],ev.min()/max(np.linalg.norm(W)**2,1e-300))
        worst['c2']=min(worst['c2'],(np.linalg.norm(tl(W))**2-np.linalg.norm(E)**2)/max(np.linalg.norm(W)**2,1e-300))
        assert abs(np.trace(E))<1e-9*np.linalg.norm(W)
    lhs=sum(abs(np.vdot(W,U)) for W,U in zip(Ws,Us))
    a=sum(abs(np.trace(N.conj().T@U)) for (N,E),U in zip(NE,Us)); b=sum(np.linalg.norm(E)*np.linalg.norm(tl(U)) for (N,E),U in zip(NE,Us))
    M=np.block([[N.conj().T@U for U in Us] for (N,E) in NE])
    M1=np.linalg.svd(M,compute_uv=False).sum(); M2=np.linalg.norm(M)
    En=sum(np.linalg.norm(W@U)**2 for W in Ws for U in Us)
    DD=np.sqrt(sum(np.linalg.norm(tl(U))**2 for U in Us)*sum(np.linalg.norm(tl(W))**2 for W in Ws))
    rhs=DD+np.sqrt(2*En); sc=rhs
    worst['c3']=min(worst['c3'],(a+b-lhs)/sc)
    worst['c4']=min(worst['c4'],(M1-a)/sc, (np.sqrt(2)*M2-M1)/sc)
    worst['c5']=min(worst['c5'],(En-M2**2)/sc**2)
    worst['mx']=min(worst['mx'],(rhs-lhs)/sc)
print({k:'%.2e'%v for k,v in worst.items()})
