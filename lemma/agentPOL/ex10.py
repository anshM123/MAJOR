import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
e=np.eye(2)
def k3(a,b,c): return np.kron(np.kron(a,b),c)
phi=(np.kron(e[0],e[0])+np.kron(e[1],e[1]))/np.sqrt(2); psi=(np.kron(e[0],e[1])+np.kron(e[1],e[0]))/np.sqrt(2)
def perm(v,order):  # v on (A,B,C) ; return with sites permuted
    return np.transpose(v.reshape(2,2,2),order).reshape(8)
U=[np.kron(e[0],phi).astype(complex),np.kron(e[0],psi).astype(complex)]
V=[perm(U[0],[1,0,2]),perm(U[1],[1,0,2])]
for nm,(a,b) in {'UU':(U,U),'VV':(V,V),'UV':(U,V)}.items():
    f=feats(a,b); print(nm,'exc %.6f'%f['exc'],'g',np.round(f['g'],6),'D',np.round(f['DU'],4),np.round(f['DV'],4),'X',round(f['XU'],4),round(f['XV'],4),'t',np.round(f['t'],4))
