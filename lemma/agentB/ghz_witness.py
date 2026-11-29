# explicit plane witness: u=(|0>|G+> + |1>|G->)/sqrt2, v=(|0>|G+> - |1>|G->)/sqrt2, G+- = (|0^m> +- |1^m>)/sqrt2 (m odd)
# claim: <v|(Phi_t^{(x)} + Psi_t^{(x)})(uu^T)|v> = 1/2[(1-2t_1) + prod_B(1-t_j) - prod_B t_j]
import numpy as np,sys
sys.path.insert(0,'.')
from plane import Fmat
rng=np.random.default_rng(0)
def ket(bits):
    v=np.array([1.])
    for b in bits: v=np.kron(v,np.eye(2)[b])
    return v
for m in [1,3,5]:
    n=m+1
    Gp=(ket([0]*m)+ket([1]*m))/np.sqrt(2); Gm=(ket([0]*m)-ket([1]*m))/np.sqrt(2)
    u=(np.kron(ket([0]),Gp)+np.kron(ket([1]),Gm))/np.sqrt(2)
    v=(np.kron(ket([0]),Gp)-np.kron(ket([1]),Gm))/np.sqrt(2)
    for _ in range(3):
        ts=list(rng.uniform(0,1,n))
        val=v@Fmat(u,ts,1,2)@v
        pred=0.5*((1-2*ts[0])+np.prod([1-t for t in ts[1:]])-np.prod(ts[1:]))
        print(m,round(val,12),round(pred,12))
    # also embedded in qutrits: same numbers since plane compression
print('sign - : v=(|1>|G+> - |0>|G->)/sqrt2')
for m in [1,3,5]:
    n=m+1
    Gp=(ket([0]*m)+ket([1]*m))/np.sqrt(2); Gm=(ket([0]*m)-ket([1]*m))/np.sqrt(2)
    u=(np.kron(ket([0]),Gp)+np.kron(ket([1]),Gm))/np.sqrt(2)
    v=(np.kron(ket([1]),Gp)-np.kron(ket([0]),Gm))/np.sqrt(2)
    for _ in range(3):
        ts=list(rng.uniform(0,1,n))
        val=v@Fmat(u,ts,-1,2)@v
        pred=0.5*((1-2*ts[0])+np.prod([1-t for t in ts[1:]])-np.prod(ts[1:]))
        print(m,round(val,12),round(pred,12))
