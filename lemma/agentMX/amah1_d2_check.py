# AMAH2(1) at d_A=d_B=2, strong form, via: FAx, FBx (invariant form, general anchors), AB lemma; brute force operators.
#  FAx: ||Z_A||_1 + 1/4||sigma||_1 <= DA_U DA_V + sqrt(E0A E1A);  FBx mirror with tau;
#  AB : ||Z_AB||_1 <= sqrt(E0AB E1AB) + ||mu||_F,  mu=(tau+sigma)/4
#  => sum_S ||Z_S||_1 <= DA DA + DB DB + sum_S sqrt(E0S E1S) <= D_U D_V + sqrt(e0(1) E1(1))  [AMAH2(1)]
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentMX")
import numpy as np
from fam2 import zeta, En, DA2, DB2, Smat, Tmat, ddet
nuc=lambda M: np.linalg.svd(M,compute_uv=False).sum()
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
R=lambda: rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
W=dict(FAx=9,FBx=9,AB=9,mu=0,split=9,AMAH1=9,AMAH1_diag=9)
for t in range(1500):
    K=rng.integers(1,5); u0,v0=R(),R()
    if t%3==1: v0=u0+0.05*R()
    Us=[R() for _ in range(K)]; Vs=[R() for _ in range(K)]
    if t%3==2: Us=[u0*rng.standard_normal()+0.2*U for U in Us]
    Z={S:np.array([[zeta(S,u0,Us[k],v0,Vs[l]) for l in range(K)] for k in range(K)]) for S in ['A','B','AB']}
    E0={S:En(S,u0,v0) for S in Z}; E1={S:sum(En(S,u,v) for u in Us for v in Vs) for S in Z}
    DAU=np.sqrt(sum(DA2(u0,u) for u in Us)); DAV=np.sqrt(sum(DA2(v0,v) for v in Vs))
    DBU=np.sqrt(sum(DB2(u0,u) for u in Us)); DBV=np.sqrt(sum(DB2(v0,v) for v in Vs))
    sig=np.array([[ddet(Smat(u0,Us[k]),Smat(v0,Vs[l])) for l in range(K)] for k in range(K)])
    tau=np.array([[ddet(Tmat(u0,Us[k]),Tmat(v0,Vs[l])) for l in range(K)] for k in range(K)])
    rA=DAU*DAV+np.sqrt(E0['A']*E1['A']); rB=DBU*DBV+np.sqrt(E0['B']*E1['B'])
    W['FAx']=min(W['FAx'],(rA-nuc(Z['A'])-nuc(sig)/4)/rA); W['FBx']=min(W['FBx'],(rB-nuc(Z['B'])-nuc(tau)/4)/rB)
    mu=(tau+sig)/4; rAB=np.sqrt(E0['AB']*E1['AB'])+np.linalg.norm(mu)
    W['AB']=min(W['AB'],(rAB-nuc(Z['AB']))/rAB)
    # check mu identity: w00 w_kl - w_0l w_k0 via rank-one structure
    split=DAU*DAV+DBU*DBV+sum(np.sqrt(E0[S]*E1[S]) for S in Z)
    lhs=sum(nuc(Z[S]) for S in Z); W['split']=min(W['split'],(split-lhs)/split)
    DU=np.sqrt(sum(np.linalg.norm(u0)**2*np.linalg.norm(u)**2-abs(np.vdot(u0,u))**2 for u in Us))
    DV=np.sqrt(sum(np.linalg.norm(v0)**2*np.linalg.norm(v)**2-abs(np.vdot(v0,v))**2 for v in Vs))
    full=DU*DV+np.sqrt(sum(E0.values())*sum(E1.values()))
    W['AMAH1']=min(W['AMAH1'],(full-lhs)/full)
    W['AMAH1_diag']=min(W['AMAH1_diag'],(full-sum(np.abs(np.diag(Z[S])).sum() for S in Z))/full)
print({k:'%.2e'%v for k,v in W.items()})
