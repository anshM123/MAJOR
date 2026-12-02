import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *
d=int(sys.argv[1]); which=sys.argv[2]; m=d*d
X=np.load('min_%s_%d.npy'%(which,d))
np.set_printoptions(precision=3,suppress=True)
for p in X[:8]:
    q=p[:4*m]+1j*p[4*m:]; M=[q[m*k:m*k+m].reshape(d,d) for k in range(4)]
    M=[Y/np.linalg.norm(Y) for Y in M]
    z,E0,E1,D,DA,DB=allq(*M)
    sA,sB=P1slacks(*M)
    print('|z| A B AB: %.3f %.3f %.3f'%(abs(z['A']),abs(z['B']),abs(z['AB'])),
      ' E0 A B AB: %.3f %.3f %.3f'%(E0['A'],E0['B'],E0['AB']),' E1: %.3f %.3f %.3f'%(E1['A'],E1['B'],E1['AB']),
      ' D DA DB %.3f %.3f %.3f'%(D,DA,DB),' P1slk %.3f %.3f'%(sA,sB), 'pl1 %.1e II %.1e'%(slack_pl1(*M),slack_II(*M)),
      ' sv U0',np.linalg.svd(M[0],compute_uv=False),'sv V0',np.linalg.svd(M[2],compute_uv=False))
