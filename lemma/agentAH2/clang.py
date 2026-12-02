import numpy as np
def tr1(C): return np.einsum('aiaj->ij',C.reshape(3,3,3,3))
def tr2(C): return np.einsum('iaja->ij',C.reshape(3,3,3,3))
def n2(X): return np.vdot(X,X).real
def l1(C): return n2(C)-n2(tr1(C))
def l2(C): return n2(C)-n2(tr2(C))
def l12(C): return n2(C)-n2(tr1(C))-n2(tr2(C))+abs(np.trace(C))**2
def s1s2(u0,u1,v0,v1):
    DU=np.sqrt(max(n2(u0)*n2(u1)-abs(np.vdot(u0,u1))**2,0)); DV=np.sqrt(max(n2(v0)*n2(v1)-abs(np.vdot(v0,v1))**2,0)); return DU*DV
def Qah(u0,u1,v0,v1,lam,t):
    A=np.outer(u0,v0.conj()); B=np.outer(u1,v1.conj())
    return t*l1(A+lam[0]*B)+t*l2(A+lam[1]*B)+t*t*l12(A+lam[2]*B)+2*t*s1s2(u0,u1,v0,v1)
