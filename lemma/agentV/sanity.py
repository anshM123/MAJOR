import numpy as np, sys
sys.path.insert(0,'.')
from vlib import *
rng=np.random.default_rng(1)
for k in (1,2,3):
    C=rng.standard_normal((3**k,3**k))+1j*rng.standard_normal((3**k,3**k))
    print(k, q(C,k), qslow(C,k))
# product zero
P2=np.diag([1,1,0.]); x=rng.standard_normal(3)+1j*rng.standard_normal(3); y=rng.standard_normal(3)+0j
print('prod zero', r(np.kron(P2,np.outer(x,y.conj())),2))
C=rand_rank2(9,rng); print('rand', r(C,2), adapted_r(C,2), [best_comp_copy(C,i,2)[0] for i in range(2)])
# compress check
P,Q=adapted_PQ(C,0,2); print(np.allclose(compress(C,P,Q,0,2), emb(P,0,2)@C@emb(Q,0,2)))
P,Q=adapted_PQ(C,1,2); print(np.allclose(compress(C,P,Q,1,2), emb(P,1,2)@C@emb(Q,1,2)))
