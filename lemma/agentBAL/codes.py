import numpy as np, itertools
from ballib import *
w=np.exp(2j*np.pi/3)
X1=np.roll(np.eye(3),1,axis=0); Z1=np.diag([1,w,w**2])
def kron(*a):
    out=np.array([[1.0+0j]])
    for x in a: out=np.kron(out,x)
    return out
def code312():
    E=np.zeros((27,3))
    for a in range(3):
        for x in range(3):
            idx=(x*9+((x+a)%3)*3+((x+2*a)%3)); E[idx,a]=1/np.sqrt(3)
    return E,3
def stab_code(gens,n):
    P=np.eye(3**n,dtype=complex)
    for g in gens:
        P=P@(np.eye(3**n)+g+g@g)/3
    ev,U=np.linalg.eigh((P+P.conj().T)/2)
    V=U[:,ev>0.5]; return V
def code513():
    I=np.eye(3); g=[X1,Z1,Z1.conj().T,X1.conj().T,I]
    gens=[kron(*(g[-k:]+g[:-k])) for k in range(4)]
    V=stab_code(gens,5)
    # logical ops: Xbar = X^5, Zbar = Z^5 ; pick basis |0_L> = Zbar eigen
    Zb=kron(*[Z1]*5); Xb=kron(*[X1]*5)
    ZL=V.conj().T@Zb@V; ev,u=np.linalg.eig(ZL)
    # build basis by Xbar orbit
    v0=V@u[:,np.argmin(np.abs(ev-1))]; v0/=np.linalg.norm(v0)
    E=np.stack([v0,Xb@v0,Xb@Xb@v0],1)
    return E,5
def logical_matrix(E,b):
    basis=[]
    for i in range(3):
        for j in range(3):
            Xm=np.zeros((3,3)); Xm[i,j]=1; basis.append(Xm)
    enc=[E@Xm@E.conj().T for Xm in basis]
    G=np.array([[b_form(A,B,b) for B in enc] for A in enc])
    return G
def analyse(E,b,name):
    print(name,'iso err',np.abs(E.conj().T@E-np.eye(3)).max(),'balance defect',balance_defect(E,b))
    G=logical_matrix(E,b)
    G=(G+G.conj().T)/2
    # identity direction
    vI=np.eye(3).reshape(9)/np.sqrt(3)
    lamI=np.real(vI.conj()@G@vI)
    Ptl=np.eye(9)-np.outer(vI,vI)
    evtl=np.linalg.eigvalsh(Ptl@G@Ptl)
    print('  identity eig %.6f ; traceless eigs'%lamI, np.round(np.sort(evtl)[1:],6), ' cross |<I,G tl>|',np.abs(Ptl@G@vI).max())
    P=E@E.conj().T
    print('  q_b(P_code)/3 = %.6f'%(q(P,b)/3), ' click law of code projector',np.round(click_law(P,b),5))
    return G
if __name__=='__main__':
    for f in [code312,code513]:
        E,b=f(); analyse(E,b,f.__name__)
