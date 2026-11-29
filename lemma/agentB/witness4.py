import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
from werner_params import terms
rng=np.random.default_rng(4)
np.set_printoptions(precision=4,suppress=True)
for ts in [[0.7,0.3,0.3,0.3],[0.5,0.5,0.5,0.5001]]:
    val,u,v=minimize(4,terms(ts,1),restarts=8,iters=800,rng=rng)
    U=u.reshape((3,)*4); V=v.reshape((3,)*4)
    sp=[]
    for k in range(4):
        Uk=np.moveaxis(U,k,0).reshape(3,-1); Vk=np.moveaxis(V,k,0).reshape(3,-1)
        sp.append(np.linalg.eigvalsh(Uk@Uk.T+Vk@Vk.T))
    print(ts,val,[np.round(x,4) for x in sp])
    np.save('w4u.npy',u); np.save('w4v.npy',v)
