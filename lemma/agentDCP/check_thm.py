# check the sector identities behind the DCP dichotomy:
#  1+beta1 = 2-3h1-H1, 1+beta2 = 2-3g1-H2, H2 = H1/rho^2, gamma = -3 m1 + H1/rho, and the case flags
import torch,sys,numpy as np
from dlib import *
from examples import EXAMPLES
def check(name,C,n):
    d=sector_data(C,n); st=dcp_stats(C,n); M=st['M'].numpy(); r=d['rho']; h,g,m=d['h'],d['g'],d['m']
    e1=abs(M[0,0]-(2-3*h[1]-d['H1'])); e2=abs(M[1,1]-(2-3*g[1]-d['H2'])); e3=abs(d['H2']-d['H1']/r**2); e4=abs(M[0,1]-(-3*m[1]+d['H1']/r))
    odd=d['H1']>=-1e-12; fo1=d['FO1']<=2/3+1e-9
    print('%-26s slice %.0e  identity errs %.1e %.1e %.1e %.1e  H1=%+.4f  lmaxP1=%.4f  case: %s  |gamma|=%.4f'%(name,st['slice'],e1,e2,e3,e4,d['H1'],d['FO1'],'odd' if odd else ('even,FO1-span ok' if fo1 else 'even, FO1-span FAILS'),abs(M[0,1])))
if __name__=='__main__':
    if len(sys.argv)>1:
        n=int(sys.argv[1])
        for f in sys.argv[2:]: check(f.split('/')[-1][:26],torch.load(f),n)
    else:
        for name,f,n in EXAMPLES:
            if n>5: continue
            X,Y=f(); check(name,X@Y.conj().T,n)
