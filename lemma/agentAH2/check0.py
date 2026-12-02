import numpy as np, itertools, sys
sys.path.insert(0,'.')
from core import *
# compare with swapK brute force
n=2;d=3
def swapK(vec,K):
    T=vec.reshape([d]*(2*n)); perm=list(range(2*n))
    for j in range(n):
        if K[j]: perm[j],perm[n+j]=n+j,j
    return T.transpose(perm).reshape(-1)
rng=np.random.default_rng(1)
M=[rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)) for _ in range(4)]
U0,U1,V0,V1=M
a=[np.vdot(np.kron(U0.reshape(-1),V1.reshape(-1)),swapK(np.kron(U1.reshape(-1),V0.reshape(-1)),K)) for K in [(0,0),(1,0),(0,1),(1,1)]]
print(np.round(a,6)); print(np.round(fs(U0,V1,U1,V0),6))
