# inspect sector data of a saved slice point C (n given)
import torch,sys,numpy as np
from dlib import *
f=sys.argv[1]; n=int(sys.argv[2])
C=torch.load(f); d=sector_data(C,n)
np.set_printoptions(precision=5,suppress=True)
print('rho',d['rho'],'H1',d['H1'],'H2',d['H2'])
print('h',np.array(d['h'])); print('g',np.array(d['g'])); print('m',np.array(d['m']))
P=np.array([[d['h'][1],d['m'][1]],[np.conj(d['m'][1]),d['g'][1]]]); w,V=np.linalg.eigh(P); print('lmax',w[-1],'vec',V[:,-1])
x,y,s=svdframe(C); print('s',s)
# local spectra of x1,x2,y1,y2
for nm,v in [('x1',x[:,0]),('x2',x[:,1]),('y1',y[:,0]),('y2',y[:,1])]:
    T=v.reshape((3,)*n); sp=[]
    for i in range(n):
        Ti=torch.movedim(T,i,0).reshape(3,-1); sp.append(torch.linalg.eigvalsh(Ti@Ti.conj().T).numpy().round(4))
    print(nm,sp)
