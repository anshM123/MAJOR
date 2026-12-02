# Numerical check of every step of the FP1 proof in normal form (*):
#  sum_k|Tr(Y_k^* L X_k L)| <= sqrt(sum||X_k^0||^2 sum||Y_k^0||^2) + sqrt(TrL^2 sum_kl ||X_k L Y_l||^2),  L>0, det L=1
# Steps: C=sum Y Y^*, f eigenbasis of L C L, J=f1f1^*-f2f2^*, Z=L Y L, O=offdiag_f(Z), P=diag_f(Z).
#  (i)  <Z,X> = <P,X> + <O,X^0>                      (O traceless)
#  (ii) DC identity: sum||Y^0||^2 - sum||O||^2 = 1/2 sum|Tr(L^{-1} J L Y)|^2 ; pointwise: ||Y^0||^2-||O||^2 = 1/2|Tr(L^-1 J L Y)|^2 + 2Re(conj(eta)<f1,L Y Y^* L f2>), eta=<f1,L^-2 f2>
#  (iii) sum_k|<P_k,X_k>| <= sqrt(TrL^2) sqrt(sum_k sum_i kappa_i ||X_k f_i||^2) = sqrt(TrL^2 * energy)
import numpy as np, sys
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
tl=lambda X: X-np.trace(X)/2*np.eye(2)
def rnd():
    Z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); k=rng.integers(0,4)
    if k==1: Z=np.outer(Z[0],Z[1].conj())
    if k==2: Z=np.diag(np.diag(Z))+1e-3*Z
    return Z*np.exp(rng.uniform(-2,2))
W=dict(i=0,ii=0,iipt=0,iii_a=9,iii_b=9,iii_c=9,total=9,DC=9)
for t in range(20000):
    K=rng.integers(1,5)
    if t%2==0: L=np.diag(np.exp([s:=rng.uniform(-2.5,2.5),-s]))
    else:   # general positive L with det 1 (non-diagonal: proof is basis-free)
        A=rng.standard_normal((2,2)); L=A@A.T+0.1*np.eye(2); L/=np.sqrt(np.linalg.det(L))
    Li=np.linalg.inv(L)
    Xs=[rnd() for _ in range(K)]; Ys=[rnd() for _ in range(K)]
    C=sum(Y@Y.conj().T for Y in Ys); kap,F=np.linalg.eigh(L@C@L)
    f=[F[:,0],F[:,1]]; J=np.outer(f[0],f[0].conj())-np.outer(f[1],f[1].conj())
    Zs=[L@Y@L for Y in Ys]
    Ps=[sum(np.vdot(fi,Z@fi)*np.outer(fi,fi.conj()) for fi in f) for Z in Zs]; Os=[Z-P for Z,P in zip(Zs,Ps)]
    lhs=sum(abs(np.trace(Y.conj().T@L@X@L)) for X,Y in zip(Xs,Ys))
    sc=max(lhs,1e-300)
    for X,Z,P,O in zip(Xs,Zs,Ps,Os):
        W['i']=max(W['i'],abs(np.vdot(Z,X)-np.vdot(P,X)-np.vdot(O,tl(X)))/max(np.linalg.norm(Z)*np.linalg.norm(X),1e-300))
    bud=sum(np.linalg.norm(tl(Y))**2 for Y in Ys); cost=sum(np.linalg.norm(O)**2 for O in Os)
    defi=0.5*sum(abs(np.trace(Li@J@L@Y))**2 for Y in Ys)
    W['ii']=max(W['ii'],abs(bud-cost-defi)/max(bud,1e-300)); W['DC']=min(W['DC'],(bud-cost)/max(bud,1e-300))
    eta=np.vdot(f[0],Li@Li@f[1])   # H_12 = <f1, L^-2 f2>
    for Y,O in zip(Ys,Os):
        lhs_p=np.linalg.norm(tl(Y))**2-np.linalg.norm(O)**2
        rhs_p=0.5*abs(np.trace(Li@J@L@Y))**2+2*np.real(np.conj(eta)*np.vdot(f[0],L@Y@Y.conj().T@L@f[1]))
        W["iipt"]=max(W["iipt"],abs(lhs_p-rhs_p)/max(np.linalg.norm(Y)**2,1e-300))
    nL2=[np.linalg.norm(L@fi)**2 for fi in f]
    a=sum(abs(np.vdot(P,X)) for P,X in zip(Ps,Xs))
    b=sum(np.sqrt(nL2[i])*sum(np.linalg.norm(Y.conj().T@L@f[i])*np.linalg.norm(X@f[i]) for X,Y in zip(Xs,Ys)) for i in range(2))
    c=sum(np.sqrt(nL2[i])*np.sqrt(max(kap[i],0)*sum(np.linalg.norm(X@f[i])**2 for X in Xs)) for i in range(2))
    En=sum(np.linalg.norm(X@L@Y)**2 for X in Xs for Y in Ys)
    d=np.sqrt(np.trace(L@L).real*En)
    W['iii_a']=min(W['iii_a'],(b-a)/sc); W['iii_b']=min(W['iii_b'],(c-b)/sc); W['iii_c']=min(W['iii_c'],(d-c)/sc)
    rhs=np.sqrt(sum(np.linalg.norm(tl(X))**2 for X in Xs)*bud)+d
    W['total']=min(W['total'],(rhs-lhs)/sc)
print({k:'%.2e'%v for k,v in W.items()})
