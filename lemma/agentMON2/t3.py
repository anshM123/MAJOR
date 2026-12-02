import sys; sys.path.insert(0,'.')
from olib import *
rng=np.random.default_rng(5)
sig=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]])]
def opstar(phi, dims):
    """M(phi) = sum_k (2 phi_kL - phi_k - phi_L), dims = [d1,d2,d3,2]"""
    out=np.zeros((np.prod(dims),)*2,complex)
    for k in range(3):
        out+=2*embed(rdm_mixed(phi,dims,[k,3]),[k,3],dims)-embed(rdm_mixed(phi,dims,[k]),[k],dims)-embed(rdm_mixed(phi,dims,[3]),[3],dims)
    return out
for dims in [[3,3,3,2],[4,2,3,2],[4,4,3,2],[2,2,2,2]]:
    D=np.prod(dims); worst=-9
    for i in range(200):
        r=rng.integers(1,4)
        A=rng.standard_normal((D,r))+1j*rng.standard_normal((D,r)); phi=A@A.conj().T; phi/=np.trace(phi).real
        worst=max(worst,np.linalg.eigvalsh(opstar(phi,dims))[-1])
    print(dims,'max eig of M over 200 random states',worst)
