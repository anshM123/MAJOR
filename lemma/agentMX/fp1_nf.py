# Brute-force FP1 (d_A=d_B=2) from swap operators, and normal form U0=I, V0=Lam check.
import numpy as np
D=4; I16=np.eye(16)
def perm(p):
    T=np.eye(16).reshape([2,2,2,2,16]); return T.transpose(list(p)+[4]).reshape(16,16)
FA=perm((2,1,0,3)); FB=perm((0,3,2,1)); LA=I16-FA
kr=lambda a,b: np.kron(a.ravel(),b.ravel())
def zA(u0,u,v0,v): return np.vdot(kr(u0,v),LA@kr(u,v0))
def EA(x,y): return np.vdot(kr(x,y),LA@kr(x,y)).real
def DA2(x,y): return 0.5*np.vdot(kr(x,y),(I16-FA)@(I16+FB)@kr(x,y)).real
def fp1(u0,v0,Us,Vs):
    lhs=sum(abs(zA(u0,u,v0,v)) for u,v in zip(Us,Vs))
    DU=sum(DA2(u0,u) for u in Us); DV=sum(DA2(v0,v) for v in Vs)
    E0=EA(u0,v0); E1=sum(EA(u,v) for u in Us for v in Vs)
    return lhs, np.sqrt(DU*DV), np.sqrt(E0*E1), dict(DU=DU,DV=DV,E0=E0,E1=E1)
adj=lambda X: np.trace(X)*np.eye(2)-X
tl=lambda X: X-np.trace(X)/2*np.eye(2)
if __name__=="__main__":
    rng=np.random.default_rng(3); err=0
    for t in range(50):
        l0=rng.uniform(0.05,1); l1=np.sqrt(1-l0**2) if t%2 else rng.uniform(.1,2); Lam=np.diag([l0,l1])
        K=3; Us=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
        Vs=[rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)) for _ in range(K)]
        lhs,dd,ee,dct=fp1(np.eye(2),Lam,Us,Vs)
        Om=adj(Lam); Ws=[adj(V) for V in Vs]
        lhs2=sum(abs(np.vdot(W,Om@U)) for W,U in zip(Ws,Us))
        DU2=sum(np.linalg.norm(tl(U))**2 for U in Us)
        DV2=sum(0.5*(np.linalg.norm(Om@V)**2-abs(np.trace(V@Lam))**2+np.linalg.norm(V@Lam)**2) for V in Vs)
        E02=np.linalg.det(Lam)**2*0+ (np.trace(Lam@Lam)-np.trace(Lam@Lam)*0)  # placeholder
        E0=(np.trace(Lam@Lam)*2-np.trace(Lam@Lam)).real  # delta(I,Lam^2)=2TrL^2-TrL^2
        E1=sum(np.linalg.norm(W@U)**2 for W in Ws for U in Us)
        err=max(err,abs(lhs-lhs2),abs(dct['DU']-DU2),abs(dct['DV']-DV2),abs(dct['E0']-E0),abs(dct['E1']-E1))
    print('normal-form formula max err',err)
