# Check of the family P1x_A proof (normal form) and of AMAH2(1) at d=2 (strong trace-norm form).
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np
from fam2 import fam, zeta, En
adj=lambda X: np.trace(X)*np.eye(2)-X; tl=lambda X: X-np.trace(X)/2*np.eye(2)
nuc=lambda M: np.linalg.svd(M,compute_uv=False).sum()
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def rnd():
    Z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); k=rng.integers(0,4)
    if k==1: Z=np.outer(Z[0],Z[1].conj())
    if k==2: Z=np.diag(np.diag(Z))+1e-3*Z
    return Z*np.exp(rng.uniform(-1.5,1.5))
W=dict(sig=0,ED=9,Ebud=9,En=9,orth=0,normeq=0,chain=9,FAx=9)
for t in range(3000):
    K=rng.integers(1,5); s=rng.uniform(-2,2); L=np.diag(np.exp([s,-s])); Li=np.linalg.inv(L); H=Li@Li
    Xs=[rnd() for _ in range(K)]; Ys=[rnd() for _ in range(K)]
    # (1) sigma (brute force) vs 4 s
    if t<300:
        r=fam(np.eye(2),L,[adj(X) for X in Xs],[L@Y for Y in Ys])
        s4=np.array([[4*np.trace(tl(X)@L@tl(Y)@Li) for Y in Ys] for X in Xs])
        W['sig']=max(W['sig'],min(np.abs(r['sig']-s4).max(),np.abs(r['sig']+s4).max())/np.abs(s4).max())
    A=np.array([[np.trace(Y.conj().T@L@X@L) for Y in Ys] for X in Xs])
    S=np.array([[np.trace(tl(X)@L@tl(Y)@Li) for Y in Ys] for X in Xs])
    lhs=nuc(A)+nuc(S)
    DD=np.sqrt(sum(np.linalg.norm(tl(X))**2 for X in Xs)*sum(np.linalg.norm(tl(Y))**2 for Y in Ys))
    E=np.sqrt(np.trace(L@L)*sum(np.linalg.norm(X@L@Y)**2 for X in Xs for Y in Ys))
    W['FAx']=min(W['FAx'],(DD+E-lhs)/(DD+E))
    # proof chain with optimal unitaries: A -> U=I after remixing; build G
    Ua,sa,Vah=np.linalg.svd(A)      # A = Ua diag Vah ; Re Tr(Q A) max at Q = Vah^* Ua^*
    Q=Vah.conj().T@Ua.conj().T       # Q_{lk}: Re sum_{kl} Q_lk A_kl = ||A||_1
    Yt=[sum(np.conj(Q[l,k])*Ys[l] for l in range(K)) for k in range(K)]   # Ytilde_k = sum_l conj(Q_lk) Y_l
    St=np.array([[np.trace(tl(X)@L@tl(Y)@Li) for Y in Yt] for X in Xs])
    Us,ss,Vsh=np.linalg.svd(St); G=Vsh.conj().T@Us.conj().T             # Re Tr(G St) = ||St||_1 = ||S||_1
    C=sum(Y@Y.conj().T for Y in Yt); kap,F=np.linalg.eigh(L@C@L); kap=np.maximum(kap,0)
    J=np.diag([1,-1]); toF=lambda M: F.conj().T@M@F
    Zs=[toF(L@Y@L) for Y in Yt]; Hf=toF(H)
    Ps=[np.diag(np.diag(Z)) for Z in Zs]; Os=[Z-P for Z,P in zip(Zs,Ps)]
    dl=[np.trace(Hf@J@Z) for Z in Zs]; Rs=[(Z@Hf)-np.diag(np.diag(Z@Hf)) for Z in Zs]
    Ns=[Ps[k].conj().T+sum(G[l,k]*Rs[l] for l in range(K)) for k in range(K)]
    Es=[Os[k].conj().T+sum(G[l,k]*dl[l] for l in range(K))/2*J for k in range(K)]
    Phis=[Zs[k].conj().T+sum(G[l,k]*tl(Zs[l]@Hf) for l in range(K)) for k in range(K)]
    Xf=[toF(X) for X in Xs]
    tot=np.real(sum(np.trace(X@P) for X,P in zip(Xf,Phis)))
    W['chain']=min(W['chain'],(tot-lhs)/lhs if lhs>0 else 0)   # should be 0 (equality)
    W['orth']=max(W['orth'],max(abs(np.trace(Ph-N-E)) +np.linalg.norm(Ph-N-E) for Ph,N,E in zip(Phis,Ns,Es))/max(1,max(np.linalg.norm(P) for P in Phis)))
    budD=sum(np.linalg.norm(tl(Y))**2 for Y in Ys); W['Ebud']=min(W['Ebud'],(budD-sum(np.linalg.norm(E)**2 for E in Es))/budD)
    en=sum((np.linalg.norm(N[i])**2)/kap[i] for N in Ns for i in range(2) if kap[i]>1e-14*kap.max())
    W['En']=min(W['En'],1-en/np.trace(L@L))
    for i in range(2):
        j=1-i; a=L@F[:,i]; b=Li@F[:,j]
        W['normeq']=max(W['normeq'],abs(np.vdot(a,b))/np.linalg.norm(a)**2+abs(np.linalg.norm(a)-np.linalg.norm(b))/np.linalg.norm(a))
    W['ED']=min(W['ED'],(DD+E-(np.sqrt(sum(np.linalg.norm(tl(X))**2 for X in Xs)*sum(np.linalg.norm(E_)**2 for E_ in Es))
              +np.sqrt(sum(kap[i]*np.linalg.norm(X[:,i])**2 for X in Xf for i in range(2))*en)))/(DD+E))
print({k:'%.2e'%v for k,v in W.items()})
