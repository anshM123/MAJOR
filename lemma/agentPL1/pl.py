# core quantities for the phased L1 (AH2(1)); vectors are d x d matrices (rows=site A, cols=site B)
import numpy as np
def ip(X,Y): return np.vdot(X,Y)
def n2(X): return np.vdot(X,X).real
def fs(U0,V1,U1,V0):
    # <u0 v1|F_K|u1 v0>, K = (), A, B, AB
    f0=np.trace(U0.conj().T@U1)*np.trace(V1.conj().T@V0)
    fA=np.trace(U0.conj().T@V0@V1.conj().T@U1)
    fB=np.trace(U0.conj().T@U1@V1.conj().T@V0)
    fAB=np.trace(U0.conj().T@V0)*np.trace(V1.conj().T@U1)
    return np.array([f0,fA,fB,fAB])
W=dict(A=np.array([1,-1,0,0]),B=np.array([1,0,-1,0]),AB=np.array([1,-1,-1,1]),F=np.array([1,0,0,-1]))
def zeta(U0,U1,V0,V1):
    f=fs(U0,V1,U1,V0); return {k:f@w for k,w in W.items()}
def Ediag(U,V):
    f=fs(U,V,U,V); return {k:(f@w).real for k,w in W.items()}
def gram(X,Y): return max(n2(X)*n2(Y)-abs(ip(X,Y))**2,0.)
def DAsq(X,Y):  # (D^A)^2 = 1/2 <XY|(I-F_A)(I+F_B)|XY>
    h=fs(X,Y,X,Y); return max(0.5*(h[0]-h[1]+h[2]-h[3]).real,0.)
def DBsq(X,Y):
    h=fs(X,Y,X,Y); return max(0.5*(h[0]+h[1]-h[2]-h[3]).real,0.)
def allq(U0,U1,V0,V1):
    z=zeta(U0,U1,V0,V1); E0=Ediag(U0,V0); E1=Ediag(U1,V1)
    DU=np.sqrt(gram(U0,U1)); DV=np.sqrt(gram(V0,V1))
    DA=np.sqrt(DAsq(U0,U1)*DAsq(V0,V1)); DB=np.sqrt(DBsq(U0,U1)*DBsq(V0,V1))
    return z,E0,E1,DU*DV,DA,DB
def r(E0,E1,k): return np.sqrt(max(E0[k],0)*max(E1[k],0))
def slack_pl1(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1)
    e0=E0['A']+E0['B']+E0['AB']; e1=E1['A']+E1['B']+E1['AB']
    return D+np.sqrt(max(e0*e1,0))-abs(z['A'])-abs(z['B'])-abs(z['AB'])
def slack_II(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1)
    return DA+DB+r(E0,E1,'A')+r(E0,E1,'B')+r(E0,E1,'AB')-abs(z['A'])-abs(z['B'])-abs(z['AB'])
def P1slacks(U0,U1,V0,V1):
    z,E0,E1,D,DA,DB=allq(U0,U1,V0,V1)
    return DA+r(E0,E1,'A')-abs(z['A']), DB+r(E0,E1,'B')-abs(z['B'])
# operator-level checks
def ptA(C,d): return np.einsum('aiaj->ij',C.reshape(d,d,d,d))
def ptB(C,d): return np.einsum('iaja->ij',C.reshape(d,d,d,d))
def ell(C,d,S):
    c=n2(C); a=n2(ptA(C,d)); b=n2(ptB(C,d)); t=abs(np.trace(C))**2
    return {'A':c-a,'B':c-b,'AB':c-a-b+t,'F':c-t}[S]
def rnd(d,rng): return rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
