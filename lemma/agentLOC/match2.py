import numpy as np, sys, itertools
from loclib import *
from points import *
from matching import summary
n=int(sys.argv[1]); mode=sys.argv[2] if len(sys.argv)>2 else 'pv'
C=prodvec_point(n) if mode=='pv' else padded2_point(n)
X0,Y0=to_XY(C); pt=Point(X0,Y0,n); pt.build_A(); pt.analyse()
K=pt.K; k=K.shape[1]; print('k',k)
# reduce: G-orthonormal basis of ker A modulo symmetry directions (sym dirs are zero for all functionals)
from run3 import zero_modes
w,V=np.linalg.eigh(pt.G); Gi=V@np.diag(w**-0.5)@V.T
S=span_coords(pt,pt.sym_dirs()); Sn=np.linalg.inv(Gi)@S
Us,ss,_=np.linalg.svd(Sn,full_matrices=False); Us=Us[:,ss>1e-8*ss[0]]
Bc=np.linalg.svd(np.eye(k)-Us@Us.T)[0][:,:k-Us.shape[1]]
B=K@Gi@Bc        # param-space basis, G-orthonormal, complement of sym
m=B.shape[1]; print('reduced dim',m)
def funcs(p,t):
    Xd,Yd=pt.XY(p[None]); Ct=(pt.X0+t*Xd[0])@(pt.Y0+t*Yd[0]).conj().T
    pp,bk,lam,Ss,b=summary(Ct,n)
    vals=[lam,bk[1],bk[2]]+[bk[j] for j in range(3,n+1)]
    pair={T:b[T] for T in b if len(T)==2}
    return np.array(vals),pair
t=1e-4
base,_=funcs(np.zeros(pt.npar),0.)
nf=len(base)
diag=np.zeros((m,nf)); pairs=[]
Qm=np.zeros((nf,m,m))
for i in range(m):
    v,_=funcs(B[:,i],t); Qm[:,i,i]=(v-base)/t**2
for i in range(m):
    for j in range(i+1,m):
        v,_=funcs(B[:,i]+B[:,j],t); Qm[:,i,j]=Qm[:,j,i]=((v-base)/t**2-Qm[:,i,i]-Qm[:,j,j])/2
np.save(f'match_{mode}_{n}.npy',dict(Qm=Qm,base=base,B=B),allow_pickle=True)
names=['lam+','b1','b2']+[f'b{j}' for j in range(3,n+1)]
for a,nm in enumerate(names): print(nm,'min eig',np.linalg.eigvalsh(Qm[a])[:2],'max',np.linalg.eigvalsh(Qm[a])[-1])
# identity check vs Hessian of f/(3S): H (G-orthonormal basis) restricted
Hr=Bc.T@Gi@pt.H@Gi@Bc
Ssum=np.sum(pt.s**2)
comb=(2/3)*Qm[0]+sum((1-(-2.0)**k)/3*Qm[k] for k in range(1,n+1))
print('identity: max|H/(3S) - comb|',np.max(abs(Hr/(3*Ssum)-comb)),' max|H|',np.max(abs(Hr)))
