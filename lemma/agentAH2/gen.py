# general-dimension two-site (dA x dB) frame quantities via brute-force tensors
import numpy as np
def fsg(U0,V1,U1,V0):
    f0=np.trace(U0.conj().T@U1)*np.trace(V1.conj().T@V0)
    f1=np.trace(U0.conj().T@V0@V1.conj().T@U1)
    f2=np.trace(U0.conj().T@U1@V1.conj().T@V0)
    f12=np.trace(U0.conj().T@V0)*np.trace(V1.conj().T@U1)
    return np.array([f0,f1,f2,f12])
def secs(f,t):  # z1,z2,z12
    f0,f1,f2,f12=f; return np.array([t*(f0-f1),t*(f0-f2),t*t*(f0-f1-f2+f12)])
def D1(X,Y):
    h=fsg(X,Y,X,Y); return np.sqrt(max(0.5*(h[0]-h[1]+h[2]-h[3]).real,0))
def D2(X,Y):
    h=fsg(X,Y,X,Y); return np.sqrt(max(0.5*(h[0]+h[1]-h[2]-h[3]).real,0))
def wedge(X,Y):
    n=lambda Z:np.vdot(Z,Z).real
    return np.sqrt(max(n(X)*n(Y)-abs(np.vdot(X,Y))**2,0))
