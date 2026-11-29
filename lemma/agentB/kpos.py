# real 3-positivity of P_n^{+-}: (id_3 (x) P_n)(uu^T) >= 0 ?  and the "t=0 ancilla" version (D(x)Phi^n + s id(x)Psi^n)
import numpy as np,sys
sys.path.insert(0,'.')
from lib import *
rng=np.random.default_rng(11)
ID=(0.,1.,0.); D=(1.,0.,0.)
for n in [1,2,3]:
    for s in [1,-1]:
        t1=[(1.,[ID]+[PHI]*n),(s,[ID]+[PSI]*n)]
        t2=[(1.,[D]+[PHI]*n),(s,[ID]+[PSI]*n)]
        r=6 if n<3 else 3
        a=minimize(n+1,t1,restarts=r,iters=300,rng=rng)[0]
        b=minimize(n+1,t2,restarts=r,iters=300,rng=rng)[0]
        print(n,s,'3-pos min',round(a,6),' ancilla(t=0) min',round(b,8),flush=True)
