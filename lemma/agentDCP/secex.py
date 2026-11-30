import torch,sys,numpy as np
from dlib import *
from examples import EXAMPLES
def report(name,C,n):
    d=sector_data(C,n)
    print('%-26s rho=%.3f h=%s g=%s m1=%.4f%+.4fi H1=%.4f H2=%.4f eigMA=(%.4f,%.4f) lmaxP1=%.4f'%(name,d['rho'],np.round(d['h'],4).tolist(),np.round(d['g'],4).tolist(),d['m'][1].real,d['m'][1].imag,d['H1'],d['H2'],d['eigMA'][0],d['eigMA'][1],d['FO1']))
if __name__=='__main__':
    if len(sys.argv)>1:
        n=int(sys.argv[1])
        for f in sys.argv[2:]: report(f.split('/')[-1],torch.load(f),n)
    else:
        for name,f,n in EXAMPLES:
            if n>5: continue
            X,Y=f(); report(name,X@Y.conj().T,n)
