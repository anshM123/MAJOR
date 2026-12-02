import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
e=np.eye(8,dtype=complex)
U=[e[0b000],e[0b011]]; V=[e[0b000],e[0b101]]
for nm,(a,b) in {'UU':(U,U),'VV':(V,V),'UV':(U,V)}.items():
    f=feats(a,b); print(nm,'exc %.6f'%f['exc'],'g',np.round(f['g'],6),'D',np.round(f['DU'],4),np.round(f['DV'],4),'X',round(f['XU'],4),round(f['XV'],4))
