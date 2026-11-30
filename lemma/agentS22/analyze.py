import sys, torch, numpy as np, itertools
from s22lib import *
n=int(sys.argv[2]); d=int(sys.argv[3])
p=torch.load(sys.argv[1])
X=torch.complex(p[0],p[1]); Y=torch.complex(p[2],p[3])
C=(X@Y.conj().T).numpy()
U,s,Vh=np.linalg.svd(C); r=2
print("sv",s[:4]/s[0])
E=U[:,:2]; F=Vh[:2].conj().T
def marg1(vecs,i):
    T=vecs.reshape((d,)*n+(vecs.shape[1],))
    T=np.moveaxis(T,i,0).reshape(d,-1)
    return T@T.conj().T
for i in range(n):
    a=np.linalg.eigvalsh(marg1(E,i)); b=np.linalg.eigvalsh(marg1(F,i)); c=np.linalg.eigvalsh(marg1(np.hstack([E,F]),i))
    print(i,"ranC marg",np.round(a,4)," ranC* marg",np.round(b,4)," union",np.round(c,4))
# intersection ran C and ran C*
M=np.hstack([E,F]); print("sv of [E F]:",np.round(np.linalg.svd(M,compute_uv=False),5))
# cross products ||a x b||^2 = sum_J (-1)^|J| Tr rho^a_J rho^b_J
def cross2(a,b):
    tot=0
    for k in range(n+1):
        for J in itertools.combinations(range(n),k):
            A=a.reshape((d,)*n); B=b.reshape((d,)*n)
            keep=list(J); rest=[i for i in range(n) if i not in J]
            Am=np.moveaxis(A,keep+rest,list(range(n))).reshape(d**k,-1); Bm=np.moveaxis(B,keep+rest,list(range(n))).reshape(d**k,-1)
            ra=Am@Am.conj().T; rb=Bm@Bm.conj().T
            tot+=(-1)**k*np.real(np.trace(ra@rb))
    return tot
e1,e2=E[:,0],E[:,1]; f1,f2=F[:,0],F[:,1]
print("||e1xf1||^2",cross2(e1,f1),"||e2xf2||^2",cross2(e2,f2),"||e1xf2||^2",cross2(e1,f2),"||e2xf1||^2",cross2(e2,f1))
