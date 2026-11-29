import numpy as np, sys
import rep4
from barrier import LMI
n=int(sys.argv[1])
R = rep4.Relax4(n, verbose=False)
nx=R.norb
E=np.vstack([np.eye(nx)[[R.norm]], R.Rel]); e=np.concatenate([np.ones(1), np.zeros(R.Rel.shape[0])])
P=LMI([(b[3],b[4]) for b in R.blocks], E, e, R.objp)
y=np.zeros(P.f)
print('mineig at 0', P.mineig(y))
t = P.mineig(y)-1
for it in range(30):
    g,H,ld,invs,gt,Ht,htt = P.newton_parts(y,t)
    print(it, t, P.mineig(y), np.linalg.norm(g), gt)
    y = P.phase1(y, maxit=5) if False else y
    break
y=P.phase1(np.zeros(P.f))
print('ok', P.mineig(y))
