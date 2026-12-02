import numpy as np,sys
sys.path.insert(0,'.')
from gen import *
t=2/3
p=np.load('best_pd.npy'); q=p[:36]+1j*p[36:]; M=[q[9*k:9*k+9].reshape(3,3) for k in range(4)]; M=[X/np.linalg.norm(X) for X in M]
U0,U1,V0,V1=M
f0,f1,f2,f12=fsg(U0,V1,U1,V0)
print('g as,sa,aa',np.round([(f0-f1+f2-f12)/4,(f0+f1-f2-f12)/4,(f0-f1-f2+f12)/4],4))
for nm,X in zip(['U0','U1','V0','V1'],M): print(nm,'sv',np.round(np.linalg.svd(X,compute_uv=False),3))
G=np.array([[np.vdot(X,Y) for Y in M] for X in M]); print(np.round(abs(G),3))
g=[fsg(U,V,U,V) for U,V in [(U0,V0),(U1,V1)]]; print('e',[(t*(x@[2,-1,-1,0])+t*t*(x@[1,-1,-1,1])).real for x in g],'D',wedge(U0,U1)*wedge(V0,V1))
