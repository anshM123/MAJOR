import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentPT")
import numpy as np
from ptlib import *
rng=np.random.default_rng(5)
for n,d in [(1,3),(2,3),(3,2),(4,2),(5,2)]:
    D=d**n
    for t in range(2):
        U=np.linalg.qr(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))[0]
        Wp=np.linalg.qr(rng.standard_normal((D,2))+1j*rng.standard_normal((D,2)))[0]
        I=info(U,Wp,n,d); print(n,d,'slack=%.2e q=%.4f Rev=%s'%(I['slack'],I['q'],np.round(I['Rev'],5)))
        print('   R offdiag',np.round(I['R']-np.diag(np.diag(I['R'])),6).max(), 'K=\n',np.round(I['K'],4))  if t==0 and n==2 else None
