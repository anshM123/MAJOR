import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
from werner_params import terms
rng=np.random.default_rng(3)
np.set_printoptions(precision=4,suppress=True)
for ts,s in [([0.75,0.3],1),([0.5,0.6],-1),([0.5,0.56],-1),([0.5,0.53],-1),([0.5,0.5,0.95],-1),([0.5,0.5,0.85],-1)]:
    val,u,v=minimize(len(ts),terms(ts,s),restarts=30,iters=800,rng=rng)
    n=len(ts)
    U=u.reshape((3,)*n); V=v.reshape((3,)*n)
    # local marginal spectra
    sp=[]
    for k in range(n):
        Uk=np.moveaxis(U,k,0).reshape(3,-1); Vk=np.moveaxis(V,k,0).reshape(3,-1)
        sp.append((np.linalg.eigvalsh(Uk@Uk.T+Vk@Vk.T)))
    print(ts,s,'min',val,'local spectra',[np.round(x,4) for x in sp],flush=True)
