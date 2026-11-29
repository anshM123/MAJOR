# check: crossed form with site W=2P_A (t=1) and identity ancilla = 2[e2(GU,GV) +- e2(M)]
import numpy as np
rng=np.random.default_rng(0)
m=5
def e2(A,B=None):
    B=A if B is None else B
    return 0.5*(np.trace(A)*np.trace(B)-np.trace(A@B))
F=np.eye(9).reshape(3,3,3,3).transpose(0,1,3,2).reshape(9,9); PA2=np.eye(9)-F
for _ in range(3):
    U=rng.standard_normal((m,3));V=rng.standard_normal((m,3))
    u=U.T.reshape(-1); v=V.T.reshape(-1)   # u in R^3 (site) x R^m (anc), u_i = U[:,i]
    # two replicas: order (site1, anc1, site2, anc2); operator PA2 on (site1,site2), identity on ancillas
    G=np.kron(PA2,np.eye(m*m)).reshape(3,3,m,m,3,3,m,m).transpose(0,2,1,3,4,6,5,7).reshape(9*m*m,9*m*m)
    for s in [1,-1]:
        lhs=np.kron(u,v)@G@np.kron(u,v)+s*np.kron(u,u)@G@np.kron(v,v)
        rhs=2*(e2(U.T@U,V.T@V)+s*e2(U.T@V))
        print(s,lhs,rhs)
