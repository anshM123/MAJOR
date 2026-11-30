import numpy as np, itertools
from ballib import *
from codes import kron, stab_code, X1, Z1, code312
w=np.exp(2j*np.pi/3)
def W(a,b): return w**(a*b)*np.linalg.matrix_power(Z1,b%3)@np.linalg.matrix_power(X1,a%3)
def gen(pairs): return kron(*[W(a,b) for (a,b) in pairs])
c513=[[(1,0),(1,0),(1,1),(1,0),(1,0)],[(0,1),(0,1),(2,1),(0,1),(0,1)],[(0,0),(1,0),(2,2),(0,1),(1,2)],[(0,0),(0,1),(1,2),(2,0),(1,1)]]
c713=[[(2,2),(1,0),(0,0),(0,1),(1,2),(2,2),(0,2)],[(1,2),(0,1),(0,0),(2,0),(1,1),(1,2),(1,0)],[(1,0),(1,1),(1,1),(0,0),(2,0),(1,1),(2,0)],
      [(0,1),(2,1),(2,1),(0,0),(0,2),(2,1),(0,2)],[(2,1),(1,1),(0,2),(1,0),(0,0),(1,2),(0,1)],[(2,2),(2,1),(1,0),(0,1),(0,0),(1,1),(2,0)]]
def logical_basis(V,b):
    # any orthonormal basis of code space; G matrix in that basis (Werner-covariance tested by spectrum)
    return V
def Gmat(E,b):
    k=E.shape[1]; basis=[]
    for i in range(k):
        for j in range(k):
            Xm=np.zeros((k,k)); Xm[i,j]=1; basis.append(E@Xm@E.conj().T)
    MB=[apply_Ms(B.reshape((3,)*(2*b)),b).reshape(B.shape) for B in basis]
    return np.array([[np.vdot(A,MB_) for MB_ in MB] for A in basis])
def report(name,E,b):
    k=E.shape[1]
    G=Gmat(E,b); G=(G+G.conj().T)/2
    vI=np.eye(k).reshape(k*k)/np.sqrt(k); lamI=np.real(vI@G@vI)
    Pt=np.eye(k*k)-np.outer(vI,vI); ev=np.sort(np.linalg.eigvalsh(Pt@G@Pt))[k*0+1:]
    print('%-12s b=%d k=%d balance-defect %.1e | identity eig %.6f | traceless eigs min %.6f max %.6f | min eig of full G %.6f | cross %.1e'%(name,b,k,balance_defect(E,b),lamI,ev.min(),ev.max(),np.linalg.eigvalsh(G).min(),np.abs(Pt@G@vI).max()))
    X=E[:,[0]]@E[:,[1]].conj().T
    print('     click law of encoded |0><1| :',np.round(click_law(X,b),4),' ratio',round(ratio(X,b),6))
    return G
codes={}
E,b=code312(); codes['[[3,1,2]]']=(E,b)
codes['((3,2,2))']=(E[:,:2],3)
codes['[[5,1,3]]']=(stab_code([gen(g) for g in c513],5),5)
codes['[[7,1,3]]']=(stab_code([gen(g) for g in c713],7),7)
Gs={}
for nm,(E,b) in codes.items():
    Gs[nm]=report(nm,E,b)
# AME(4,3) as a padding state
v=np.zeros(81)
for x1 in range(3):
    for x2 in range(3):
        v[x1*27+x2*9+((x1+x2)%3)*3+((2*x1+x2)%3)]=1/3
A=np.outer(v,v); print('AME(4,3) padding: ratio %.6f, click law'%ratio(A,4),np.round(click_law(A,4),4), ' (GHZ_4 padding ratio 0.729167)')
P=codes['((3,2,2))'][0]; Pp=P@P.T; print('((3,2,2)) projector itself: ratio %.6f  click law'%ratio(Pp,3),np.round(click_law(Pp,3),4))
np.save('Gs.npy',{k:v for k,v in Gs.items()},allow_pickle=True)
