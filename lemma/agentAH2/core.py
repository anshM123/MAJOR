import numpy as np
t=2/3
def fs(U0,V1,U1,V0):
    # <u0 v1 | F_K | u1 v0>, K in {(),1,2,12}
    f0=np.trace(U0.conj().T@U1)*np.trace(V1.conj().T@V0)
    f1=np.trace(U0.conj().T@V0@V1.conj().T@U1)
    f2=np.trace(U0.conj().T@U1@V1.conj().T@V0)
    f12=np.trace(U0.conj().T@V0)*np.trace(V1.conj().T@U1)
    return f0,f1,f2,f12
def sectors(U0,V1,U1,V0):
    f0,f1,f2,f12=fs(U0,V1,U1,V0)
    return np.array([t*(f0-f1),t*(f0-f2),t*t*(f0-f1-f2+f12)])
def quants(U0,U1,V0,V1):
    z=sectors(U0,V1,U1,V0)
    e0=sectors(U0,V0,U0,V0).sum().real; e1=sectors(U1,V1,U1,V1).sum().real
    n=lambda X:np.vdot(X,X).real
    DU=np.sqrt(max(n(U0)*n(U1)-abs(np.vdot(U0,U1))**2,0)); DV=np.sqrt(max(n(V0)*n(V1)-abs(np.vdot(V0,V1))**2,0))
    return z,e0,e1,DU,DV
def rhs(U0,U1,V0,V1):
    z,e0,e1,DU,DV=quants(U0,U1,V0,V1); return t*DU*DV+np.sqrt(max(e0,0)*max(e1,0))
def ahslack(U0,U1,V0,V1):
    z,e0,e1,DU,DV=quants(U0,U1,V0,V1); return t*DU*DV+np.sqrt(max(e0,0)*max(e1,0))-np.abs(z).sum()
def hslack(U0,U1,V0,V1):
    z,e0,e1,DU,DV=quants(U0,U1,V0,V1); return t*DU*DV+np.sqrt(max(e0,0)*max(e1,0))-abs(z.sum())
