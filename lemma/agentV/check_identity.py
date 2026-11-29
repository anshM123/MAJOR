# Check the critical-point identity (proved in V.md, Prop. V2):
#  at a critical point C of r on rank-2 with value m, for unit e,f at copy i, P=I-ee*, Q=I-ff*,
#  Delta := q(PCQ) - m||PCQ||^2 = R_e + K_f + q'_m(C_ef) - 2t Re[conj(g) q'(T,C_ef)] - t q'(S),
#  g=<e|f>, T=Tr_i C, S = C_ee + C_ff - conj(g) C_ef, R_e = sum_b q'_m(<e|C|b>), K_f = sum_a q'_m(<a|C|f>).
import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
k=int(sys.argv[1]); t=float(sys.argv[2]); rng=np.random.default_rng(5); N=3**k; Np=3**(k-1)
def blk(C,x,y,i):   # <x|_i C |y>_i as (k-1)-copy operator
    A=3**i; B=3**(k-1-i)
    T=C.reshape(A,3,B,A,3,B)
    return np.einsum('a,xayzbw,b->xyzw',x.conj(),T,y).reshape(Np,Np)
def qp(X,Y=None):
    Y=X if Y is None else Y
    return np.vdot(X,Wapply(Y,k-1,t=t))
for trial in range(3):
    m,C,x=minimise_r(k,t=t,rng=rng,iters=30000)
    U,V=unpackUV(x,N); Cn=U@V.conj().T; gnorm=np.linalg.norm(rgrad_UV(x,k,t=t)[1])
    C=C; m=r(C,k,t=t)
    print(f'critical point: m={m:.6f}, |grad|={gnorm:.1e}')
    for i in range(k):
        T=sum(blk(C,np.eye(3)[a],np.eye(3)[a],i) for a in range(3))
        for _ in range(3):
            e=rng.standard_normal(3)+1j*rng.standard_normal(3); e/=np.linalg.norm(e)
            f=rng.standard_normal(3)+1j*rng.standard_normal(3); f/=np.linalg.norm(f)
            P=np.eye(3)-np.outer(e,e.conj()); Q=np.eye(3)-np.outer(f,f.conj())
            Cc=compress(C,P,Q,i,k); lhs=q(Cc,k,t=t)-m*np.vdot(Cc,Cc).real
            qm=lambda X: qp(X).real-m*np.vdot(X,X).real
            Re_=sum(qm(blk(C,e,np.eye(3)[b],i)) for b in range(3))
            Kf=sum(qm(blk(C,np.eye(3)[a],f,i)) for a in range(3))
            g=np.vdot(e,f); Cef=blk(C,e,f,i); S=blk(C,e,e,i)+blk(C,f,f,i)-np.conj(g)*Cef
            rhs=Re_+Kf+qm(Cef)-2*t*(np.conj(g)*qp(T,Cef)).real-t*qp(S).real
            # P=Q formula
            Cee=blk(C,e,e,i); Ccc=compress(C,P,P,i,k); lhs2=q(Ccc,k,t=t)-m*np.vdot(Ccc,Ccc).real
            rhs2=(1-t)*qp(Cee).real-m*np.vdot(Cee,Cee).real
            print(f'  copy {i}: Delta={lhs:+.8f} formula={rhs:+.8f} | P=Q: {lhs2:+.8f} vs (1-t)q(Cee)-m|Cee|^2={rhs2:+.8f}')
