import numpy as np
exec(open('fast.py').read().split("if __name__")[0])
def ket(n,*a):
    v=np.zeros(3**n); idx=0
    for x in a: idx=idx*3+x
    v[idx]=1; return v
def Tq(C,n):
    Uf,S,Vh=np.linalg.svd(C); U=Uf[:,:2]; Ww=Vh[:2].conj().T*S[:2]
    return np.trace(Ww.conj().T@Lmap(U@U.conj().T,n)@Ww).real/q_(C,n)
n=3
P=np.diag([1,1,0.]);Z=np.diag([1,0,0.])
fam={}
fam['equality']=np.kron(np.kron(P,Z),Z)
for th in [0.3,0.7,1.2]:
    a=np.array([1,0,0.]); b=np.array([np.cos(th),np.sin(th),0]); fam[f'tilt{th}']=np.kron(np.kron(P,np.outer(a,b)),Z)
g0=ket(3,0,0,0); g1=ket(3,1,1,1); fam['GHZ+']=np.outer(g0,g0)+np.outer(g1,g1); fam['GHZ-']=np.outer(g0,g0)-np.outer(g1,g1)
u=25*ket(3,0,0,0)+ket(3,2,0,0)+ket(3,0,2,0)+5*ket(3,0,1,2); v=25*ket(3,1,1,1)+5*ket(3,2,0,1)+5*ket(3,0,2,1)+ket(3,1,1,2)
aa=5*ket(3,0,0,0)+ket(3,0,1,1); bb=5*ket(3,1,1,1)+ket(3,0,0,1); fam['killer']=np.outer(u,aa)+np.outer(v,bb)
for k in [5,10,20]:
    x=k*ket(3,0,0,0)-ket(3,1,1,0); y=k*ket(3,1,0,0)-ket(3,0,0,2)-ket(3,2,1,1); fam[f'C{k}']=np.outer(x,x)+np.outer(y,y)
A=np.array([1,0,0.]);B=np.array([0.5,np.sqrt(3)/2,0]); a3=np.kron(np.kron(A,A),A); b3=np.kron(np.kron(B,B),B); fam['GSCI']=np.outer(a3,a3)+np.outer(b3,b3)
# Dicke sign-flip (m=2 spectators, binary)
for f1 in [0.2,0.5]:
    f=np.array([1,f1,-f1**2]); 
    D0=np.kron([1,0,0],[1,0,0]); D1=(np.kron([1,0,0],[0,1,0])+np.kron([0,1,0],[1,0,0]))/np.sqrt(2); D2=np.kron([0,1,0],[0,1,0])
    p=f[0]*D0+f[1]*D1+f[2]*D2; q=f[0]*D0-f[1]*D1+f[2]*D2
    fam[f'dicke{f1}']=np.kron(P,np.outer(p,q))
x1=ket(3,0,0,0)+ket(3,1,0,0); 
for name,C in fam.items():
    print('%-10s T/q = %.5f   (need <= 8)   R/mu=%.4f'%(name,Tq(C,n),q_(C,n)/np.sum(abs(C)**2)/(r**n/3)))
