# (a) Z_{xy} = t q'(Tr_i C, <x|C|y>) is Hermitian at a critical point and equals the row and column q'_m-Grams;
#     Haar average of Delta = (13/144)((3-t) E - t m ||C||^2), E = t q'(Tr_i C).
# (b) second order at a thin zero with P0 = Q0: H(X) = H(par) + H(perp), and the fixed-support compression.
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
rng=np.random.default_rng(7)
def tools(k,t):
    Np=3**(k-1)
    def blk(C,x,y,i):
        A=3**i; B=3**(k-1-i); T=C.reshape(A,3,B,A,3,B)
        return np.einsum('a,xayzbw,b->xyzw',x.conj(),T,y).reshape(Np,Np)
    def qp(X,Y=None):
        Y=X if Y is None else Y
        return np.vdot(X,Wapply(Y,k-1,t=t))
    return blk,qp
k=2; t=0.45
m,C,x=minimise_r(k,t=t,rng=rng,iters=30000); m=r(C,k,t=t)
blk,qp=tools(k,t); I3=np.eye(3)
print('(a) critical point m=',m)
for i in range(k):
    T=sum(blk(C,I3[a],I3[a],i) for a in range(3))
    Z=np.array([[t*qp(T,blk(C,I3[x],I3[y],i)) for y in range(3)] for x in range(3)])
    qm=lambda X,Y: qp(X,Y)-m*np.vdot(X,Y)
    Rg=np.array([[sum(qm(blk(C,I3[y],I3[b],i),blk(C,I3[x],I3[b],i)) for b in range(3)) for y in range(3)] for x in range(3)])
    Kg=np.array([[sum(qm(blk(C,I3[a],I3[x],i),blk(C,I3[a],I3[y],i)) for a in range(3)) for y in range(3)] for x in range(3)])
    print(f' copy {i}: |Z-Z^*|={np.abs(Z-Z.conj().T).max():.1e}  |Z-rowGram|={np.abs(Z-Rg).max():.1e} |Z-colGram|={np.abs(Z-Kg).max():.1e} eig Z={np.linalg.eigvalsh((Z+Z.conj().T)/2)}')
    E=np.trace(Z).real; n2=1.0
    vals=[]
    for _ in range(20000):
        e=rng.standard_normal(3)+1j*rng.standard_normal(3); e/=np.linalg.norm(e)
        f=rng.standard_normal(3)+1j*rng.standard_normal(3); f/=np.linalg.norm(f)
        Cc=compress(C,np.eye(3)-np.outer(e,e.conj()),np.eye(3)-np.outer(f,f.conj()),i,k)
        vals.append(q(Cc,k,t=t)-m*np.vdot(Cc,Cc).real)
    vals=np.array(vals)
    print(f'   Haar mean Delta={vals.mean():.5f} +- {vals.std()/np.sqrt(len(vals)):.5f}; formula {(13/144)*((3-t)*E-t*m*n2):.5f}; min sampled {vals.min():.5f}')
# (b)
print('(b) thin zero, P0=Q0 at copy 1 (C0 = X (x) Pi_2)')
k=2; t=0.5; blk,qp=tools(k,t)
for trial in range(4):
    # random zero thin at copy 1 with P0=Q0 and fat (rank 1 here) copy 0: X (x) Pi2 rotated
    Uu=np.linalg.qr(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))[0]
    P0=Uu[:,:2]@Uu[:,:2].conj().T
    xv=rng.standard_normal(3)+1j*rng.standard_normal(3); yv=rng.standard_normal(3)+1j*rng.standard_normal(3)
    F=np.kron(xv[:,None],Uu[:,:2]); A=np.kron(yv[:,None],Uu[:,:2])
    C0=F@A.conj().T; print('  r(C0)=',r(C0,k))
    F1=rng.standard_normal(F.shape)+1j*rng.standard_normal(F.shape); A1=rng.standard_normal(A.shape)+1j*rng.standard_normal(A.shape)
    Pb=emb(P0,1,k)
    def Hval(F1,A1,eps=1e-4):
        Ce=(F+eps*F1)@(A+eps*A1).conj().T
        return q(Ce,k)/eps**2
    Hall=Hval(F1,A1); Hpar=Hval(Pb@F1,Pb@A1); Hperp=Hval(F1-Pb@F1,A1-Pb@A1)
    eps=1e-3; Ce=(F+eps*F1)@(A+eps*A1).conj().T
    print(f'  H={Hall:.6f}  H_par+H_perp={Hpar+Hperp:.6f} (H_par={Hpar:.6f}, H_perp={Hperp:.6f});'
          f' r(P0 C P0)/r(C) at eps=1e-3: {r(compress(Ce,P0,P0,1,k),k)/r(Ce,k):.4f}, adapted at copy1: {adapted_r(Ce,k)[1]/r(Ce,k):.4f}')
