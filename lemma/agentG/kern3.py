import numpy as np, sys
import rep4
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize
n=3
R = rep4.Relax4(n, verbose=False)
rng=np.random.default_rng(11)
xs=[]
for i in range(40):
    z=rand_z(n,rng); z/=np.linalg.norm(z)
    xs.append(R.moments_from_z(z))
X=np.array(xs)
print('moment rank', np.linalg.matrix_rank(X - X.mean(0), tol=1e-9)+1, 'of free', R.norb-R.Rel.shape[0])
xm=X.mean(0)
for bl in R.blocks:
    w=np.linalg.eigvalsh(R.gram(xm,bl))
    k=np.sum(w<1e-9*max(1,w.max()))
    if k: print(bl[0], bl[1], bl[2], 'size', bl[3], 'kernel', k, 'min', w.min())
