import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentSTI")
import numpy as np, time
from sti import *
for name,sg in (('GHZ3+',1),('GHZ3-',-1)):
    C=from_vecs([ket('000'),ket('111')],[ket('000'),sg*ket('111')],3)
    d2C,_=dist2(C,restarts=30)
    t=time.time(); data=step_data(C,K=2000); 
    print(name,'R/mu',Rn(C)/mu(3),'d2C',d2C,'p',[D['p'] for D in data],'b',[D['b'] for D in data],'t',time.time()-t)
    print('  mean d2_U (weighted)', [ (D['w']*D['d2']).sum()/D['w'].sum() for D in data], 'min/max', data[0]['d2'].min(), data[0]['d2'].max())
    for pn,phi in PHIS.items():
        for c in CS:
            r,per,se=step_ratio(data,d2C,c,phi)
            print('  %-12s c=%.3f ratio=%.4f +- %.4f'%(pn,c,r,se))
