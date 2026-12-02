import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *
d=int(sys.argv[1]); which=sys.argv[2]; m=d*d
X=np.load('min_%s_%d.npy'%(which,d))
for p in X:
    q=p[:4*m]+1j*p[4*m:]; M=[q[m*k:m*k+m].reshape(d,d) for k in range(4)]
    z=zeta(*M); a=np.angle([z['A'],z['B'],z['AB']])
    print('args rel to A: %.4f %.4f'%(((a[1]-a[0]+np.pi)%(2*np.pi))-np.pi,((a[2]-a[0]+np.pi)%(2*np.pi))-np.pi), ' slack %.1e'%(slack_pl1(*M)/np.prod([np.linalg.norm(Y) for Y in M])))
