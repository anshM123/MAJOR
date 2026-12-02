import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np, sys
from ptlib import *
sys.path.insert(0,'/home/user/MAJOR/lemma/agentDIR')
src=open('/home/user/MAJOR/lemma/agentDIR/ptstruct.py').read().split("rng=np.random")[0]
g={}; exec(src,g)
rng=np.random.default_rng(1)
for n,d in [(1,3),(2,3),(2,2),(3,2)]:
    D=d**n
    X=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); Y=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2))
    C=X@Y.conj().T
    a=info(X,Y,n,d); U,W=fromC(C,n,d); b=info(U,W,n,d)
    print(n,d,'mine',a['slack'],b['slack'],'q',a['q'],' brute', g['info'](C,n,d)[2], g['info'](C,n,d)[0])
    L,gX,gY=loss_grad(X,Y,n,d)
    dX=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); dY=rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)); h=1e-5
    fd=(info(X+h*dX,Y+h*dY,n,d)['slack']-info(X-h*dX,Y-h*dY,n,d)['slack'])/(2*h)
    an=np.sum((dX.conj()*gX).real)+np.sum((dY.conj()*gY).real)
    print('  grad check',fd,an)
