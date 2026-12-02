# Family-P1 at d_A = 2, general d_B, in 2x2-matrix form:
#   zeta(k) = delta(U^k U0^*, V0 V^k^*),  E(x,y) = delta(XX^*,YY^*),
#   D(u0,u)^2 = 1/2[delta(U0U0^*,UU^*) - delta(U0U^*,UU0^*)],  delta(Y,Z)=TrY TrZ - Tr YZ
# FP1: sum_k|zeta(k)| <= sqrt(sum D_U^2) sqrt(sum D_V^2) + sqrt(E0 * sum_kl E(u^k,v^l))
# usage: t4_fp1q.py dB K starts seed [check]
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
dB=int(sys.argv[1]); K=int(sys.argv[2]); starts=int(sys.argv[3]); rng=np.random.default_rng(int(sys.argv[4]))
def dl(Y,Z): return torch.trace(Y)*torch.trace(Z)-torch.trace(Y@Z)
def parts(U0,V0,Us,Vs):
    lhs=sum(torch.sqrt(dl(Us[k]@U0.conj().T,V0@Vs[k].conj().T).abs()**2+1e-30) for k in range(K))
    R=sum(u@u.conj().T for u in Us); S=sum(v@v.conj().T for v in Vs)
    E0=dl(U0@U0.conj().T,V0@V0.conj().T).real; E1=dl(R,S).real
    DU=sum(0.5*(dl(U0@U0.conj().T,u@u.conj().T)-dl(U0@u.conj().T,u@U0.conj().T)).real for u in Us)
    DV=sum(0.5*(dl(V0@V0.conj().T,v@v.conj().T)-dl(V0@v.conj().T,v@V0.conj().T)).real for v in Vs)
    rhs=torch.sqrt(torch.clamp(DU*DV,min=0)+1e-30)+torch.sqrt(torch.clamp(E0*E1,min=0)+1e-30)
    return lhs,rhs
if len(sys.argv)>5:   # brute-force check of the formulas against operator definitions
    from itertools import product
    D=2*dB; I=np.eye(D*D)
    def perm(p):
        T=np.eye(D*D).reshape([2,dB,2,dB]+[D*D]); return T.transpose(list(p)+[4]).reshape(D*D,D*D)
    FA=perm((2,1,0,3)); FB=perm((0,3,2,1)); LA=I-FA
    r=lambda: rng.standard_normal((2,dB))+1j*rng.standard_normal((2,dB))
    u0,v0,u,v=r(),r(),r(),r()
    z=np.vdot(np.kron(u0.ravel(),v.ravel()),LA@np.kron(u.ravel(),v0.ravel()))
    E=np.vdot(np.kron(u.ravel(),v.ravel()),LA@np.kron(u.ravel(),v.ravel())).real
    DA=0.5*np.vdot(np.kron(u0.ravel(),u.ravel()),(I-FA)@(I+FB)@np.kron(u0.ravel(),u.ravel())).real
    T=lambda m: torch.tensor(m)
    print('zeta',z,dl(T(u)@T(u0).conj().T,T(v0)@T(v).conj().T).item())
    print('E',E,dl(T(u)@T(u).conj().T,T(v)@T(v).conj().T).item())
    print('DA^2',DA,0.5*(dl(T(u0)@T(u0).conj().T,T(u)@T(u).conj().T)-dl(T(u0)@T(u).conj().T,T(u)@T(u0).conj().T)).real.item())
    sys.exit()
def unpack(x):
    n=2*dB; c=lambda o: torch.complex(x[o:o+n],x[o+n:o+2*n]).reshape(2,dB)
    U0=c(0); V0=c(2*n); Us=[c(4*n+2*n*k) for k in range(K)]; Vs=[c(4*n+2*n*K+2*n*k) for k in range(K)]
    nu=lambda M: M/torch.sqrt((M.abs()**2).sum())
    s=torch.sqrt(sum((u.abs()**2).sum() for u in Us)); s2=torch.sqrt(sum((v.abs()**2).sum() for v in Vs))
    return nu(U0),nu(V0),[u/s for u in Us],[v/s2 for v in Vs]
def f(x):
    l,r=parts(*unpack(x)); return (r-l)/r
from core import minimize
best=9
for s in range(starts):
    val,x=minimize(f,rng.standard_normal(4*2*dB*(1+K)),iters=500)
    best=min(best,val)
print('FP1 dA=2 dB',dB,'K',K,'starts',starts,'min rel slack %.3e'%best,flush=True)
