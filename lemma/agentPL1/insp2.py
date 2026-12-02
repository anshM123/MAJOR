import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *; from conc import *
d=2; m=4
for which in ['pl1','II']:
  X=np.load('min_%s_%d.npy'%(which,d))
  for p in X[:10]:
    q=p[:4*m]+1j*p[4*m:]; M=[q[m*k:m*k+m].reshape(d,d) for k in range(4)]
    M=[Y/np.linalg.norm(Y) for Y in M]
    a=cq(M[0],M[1]); b=cq(M[2],M[3])
    tU=a['GA']+a['GB']-a['cA']**2-a['cB']**2; tV=b['GA']+b['GB']-b['cA']**2-b['cB']**2
    sA,sB=P1slacks(*M); z=zeta(*M)
    print(which,'tangle U,V %.3f %.3f'%(tU,tV),' cA,cB U %.3f %.3f V %.3f %.3f'%(a['cA'],a['cB'],b['cA'],b['cB']),' GA GB U %.3f %.3f'%(a['GA'],a['GB']),'P1slk %.3f %.3f'%(sA,sB),'|zAB| %.3f'%abs(z['AB']), 'slk %.1e'%(slack_pl1(*M) if which=='pl1' else slack_II(*M)))
