import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pol import *
rng=np.random.default_rng(11)
S4=np.kron(np.kron(Y,Y),np.kron(Y,Y)); S3=np.kron(np.kron(Y,Y),Y)
def Psi_jr(psi,j):  # rows (j,L), cols (k,l)
    T=psi.reshape(2,2,2,2); others=[x for x in range(3) if x!=j]
    return np.transpose(T,[j,3]+others).reshape(4,4)
def Yc(p1,p2,j): return Psi_jr(p1,j).T@SS@Psi_jr(p2,j)@SS
def e2(X,Z): return 0.5*(np.trace(X)*np.trace(Z)-np.trace(X@Z))
def H(p1,p2): return p1@S4@p2
def rv(n): z=rng.standard_normal(n)+1j*rng.standard_normal(n); return z
err=[0,0,0,0]; fit=[]
for it in range(20):
    u=rv(16); v=rv(16)
    # original identity
    err[0]=max(err[0],abs(sum(e2(Yc(u,u,j),Yc(u,u,j)) for j in range(3))-0.75*H(u,u)**2))
    # POL-ID (s^2 t^2): sum_j [e2(Ys)+2 e2(YU,YV)] = 3 H_UV^2 + 1.5 H_U H_V
    lhs=sum(e2(Yc(u,v,j)+Yc(v,u,j),Yc(u,v,j)+Yc(v,u,j))+2*e2(Yc(u,u,j),Yc(v,v,j)) for j in range(3))
    err[1]=max(err[1],abs(lhs-(3*H(u,v)**2+1.5*H(u,u)*H(v,v))))
    # s^3 t: sum_j e2(YU, Ys) = 1.5 H_U H_UV
    lhs=sum(e2(Yc(u,u,j),Yc(u,v,j)+Yc(v,u,j)) for j in range(3))
    err[2]=max(err[2],abs(lhs-1.5*H(u,u)*H(u,v)))
    # invariant decomposition: sum_j Tr(YU YV) vs H_U H_V and det N, N = U^T S3 V (8x2 frames)
    Um=u.reshape(8,2); Vm=v.reshape(8,2); N=Um.T@S3@Vm
    fit.append([sum(np.trace(Yc(u,u,j)@Yc(v,v,j)) for j in range(3)), H(u,u)*H(v,v), np.linalg.det(N)])
fit=np.array(fit); c,res,_,_=np.linalg.lstsq(fit[:,1:],fit[:,0],rcond=None)
print('identity err %.1e  POL-ID err %.1e  s3t err %.1e'%tuple(err[:3]))
print('sum_j Tr(YU YV) = c1 HU HV + c2 detN : c=',np.round(c,10),' resid',np.abs(fit[:,1:]@c-fit[:,0]).max())
