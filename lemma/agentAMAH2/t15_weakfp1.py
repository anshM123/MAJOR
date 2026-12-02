# Weak FP1 (PROVED chain): sum_k|zeta_A(k)| <= sum_ij [AMAH_1 for slices (u0_i,u^k_i,v0_j,v^k_j)]
#   <= (sum_i a_i)(sum_j b_j) + sqrt(E^A_0 E^A_1) <= D_U(full) D_V(full) + sqrt(E^A_0 E^A_1)
# where i,j are B-slice indices, a_i = sqrt(sum_k ||u0_i ^ u^k_i||^2) and sum_i a_i <= D_U (family Minkowski).
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH2")
import numpy as np, torch
from core import *
rng=np.random.default_rng(21)
T=lambda m: torch.tensor(m,dtype=CD)
def w2(x,y): return (vd(x,x).real*vd(y,y).real-vd(x,y).abs()**2).item()
mins=[9,9,9,9]
for trial in range(300):
    K=rng.integers(1,5)
    r=lambda: T(rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)))
    u0,v0=r(),r(); Us=[r() for _ in range(K)]; Vs=[r() for _ in range(K)]
    lhs=sum(zeta(u0,Us[k],v0,Vs[k])[0].abs().item() for k in range(K))
    # slices over B (column index j of the 3x3 matrices): x_i = x[:, i]
    step1=0
    for i in range(3):
        for j in range(3):
            # one-site cross term at A for slices: <u0_i v_j|(I-F)|u_i v0_j> = <u0_i,u_i><v_j,v0_j> - <u0_i,v0_j><v_j,u_i>
            s=sum(abs((vd(u0[:,i],Us[k][:,i])*vd(Vs[k][:,j],v0[:,j])-vd(u0[:,i],v0[:,j])*vd(Vs[k][:,j],Us[k][:,i])).item()) for k in range(K))
            step1+=s
    a=[np.sqrt(sum(w2(u0[:,i],U[:,i]) for U in Us)) for i in range(3)]
    b=[np.sqrt(sum(w2(v0[:,j],V[:,j]) for V in Vs)) for j in range(3)]
    E0=sum(w2(u0[:,i],v0[:,j]) for i in range(3) for j in range(3))
    E1=sum(w2(U[:,i],V[:,j]) for U in Us for V in Vs for i in range(3) for j in range(3))
    step2=sum(a)*sum(b)+np.sqrt(E0*E1)
    DU=np.sqrt(sum(w2(u0.reshape(-1),U.reshape(-1)) for U in Us)); DV=np.sqrt(sum(w2(v0.reshape(-1),V.reshape(-1)) for V in Vs))
    step3=DU*DV+np.sqrt(E0*E1)
    EA0=Evec(u0[None],v0[None])[0].item(); EA1=Evec(torch.stack(Us),torch.stack(Vs))[0].item()
    mins=[min(mins[0],(step1-lhs)/step1),min(mins[1],(step2-step1)/step2),min(mins[2],(DU-sum(a))/DU),min(mins[3],1-abs(E0-EA0)/EA0-abs(E1-EA1)/EA1)]
print('min gaps: lhs<=slices %.2e ; slices<=AMAH1-sum %.2e ; sum a_i <= D_U %.2e ; energy slice identity (1 = exact) %.12f'%tuple(mins))
