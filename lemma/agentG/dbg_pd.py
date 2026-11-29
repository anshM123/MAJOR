import numpy as np, sys, time
import rep4
from barrier import LMI, pdsolve
n=int(sys.argv[1])
R = rep4.Relax4(n, verbose=False)
nx=R.norb
for name,c,iso in [('Qm iso',R.objm,1),('Qp all',R.objp,0)]:
    E=[np.eye(nx)[[R.norm]], R.Rel]; e=[np.ones(1), np.zeros(R.Rel.shape[0])]
    if iso:
        zi=np.where(R.zero)[0]; Z=np.zeros((len(zi),nx)); Z[np.arange(len(zi)),zi]=1; E.append(Z); e.append(np.zeros(len(zi)))
    P=LMI([(b[3],b[4]) for b in R.blocks], np.vstack(E), np.concatenate(e), c, verbose=False)
    t=time.time(); po,do,y=pdsolve(P, verbose=('-v' in sys.argv))
    print(n, name, 'pobj %.3e dobj %.3e  %.0fs'%(po,do,time.time()-t), flush=True)
