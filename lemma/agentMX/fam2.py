# Brute-force family tools at d_A=d_B=2. Vectors as 2x2 matrices (row A, col B), u = vec row-major.
import numpy as np
I16=np.eye(16)
def perm(p):
    T=np.eye(16).reshape([2,2,2,2,16]); return T.transpose(list(p)+[4]).reshape(16,16)
FA=perm((2,1,0,3)); FB=perm((0,3,2,1))
LS={'A':I16-FA,'B':I16-FB,'AB':(I16-FA)@(I16-FB)}
kr=lambda a,b: np.kron(a.ravel(),b.ravel())
eps=np.array([[0,1],[-1,0]])
def zeta(S,u0,u,v0,v): return np.vdot(kr(u0,v),LS[S]@kr(u,v0))
def En(S,x,y): return np.vdot(kr(x,y),LS[S]@kr(x,y)).real
def DA2(x,y): return 0.5*np.vdot(kr(x,y),(I16-FA)@(I16+FB)@kr(x,y)).real
def DB2(x,y): return 0.5*np.vdot(kr(x,y),(I16+FA)@(I16-FB)@kr(x,y)).real
def Smat(U0,U1): return U0@eps@U1.T-U1@eps@U0.T      # Sym^2 A  (norm = 2 D^B)
def Tmat(U0,U1): return U0.T@eps@U1-U1.T@eps@U0      # Sym^2 B  (norm = 2 D^A)
def ddet(S,S2): return np.trace(S)*np.trace(S2)-np.trace(S@S2)
def fam(u0,v0,Us,Vs):
    K=len(Us); r={}
    for S in ['A','B','AB']:
        r['z'+S]=np.array([zeta(S,u0,Us[k],v0,Vs[k]) for k in range(K)])
        r['E0'+S]=En(S,u0,v0); r['E1'+S]=sum(En(S,u,v) for u in Us for v in Vs)
    r['DAU']=np.sqrt(sum(DA2(u0,u) for u in Us)); r['DAV']=np.sqrt(sum(DA2(v0,v) for v in Vs))
    r['DBU']=np.sqrt(sum(DB2(u0,u) for u in Us)); r['DBV']=np.sqrt(sum(DB2(v0,v) for v in Vs))
    r['sig']=np.array([[ddet(Smat(u0,Us[k]),Smat(v0,Vs[l])) for l in range(K)] for k in range(K)])
    r['tau']=np.array([[ddet(Tmat(u0,Us[k]),Tmat(v0,Vs[l])) for l in range(K)] for k in range(K)])
    return r
if __name__=="__main__":
    rng=np.random.default_rng(0); R=lambda: rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))
    u0,v0,u,v=R(),R(),R(),R()
    print('|T|=2DA',np.linalg.norm(Tmat(u0,u))-2*np.sqrt(DA2(u0,u)),' |S|=2DB',np.linalg.norm(Smat(u0,u))-2*np.sqrt(DB2(u0,u)))
    # AB: zeta_AB = conj(w(u0,v)) w(u,v0), w(x,y)=<eps eps|x y>;  det N = w00 w11 - w01 w10 = (tau+sig)/4 ?
    ee=np.kron(np.kron(np.array([0,1,-1,0]),1),1)
    def w(x,y): # <eps_A eps_B | x (x) y> with ordering A1 B1 A2 B2
        return np.einsum('ab,cd,ac,bd->',x,y,eps,eps)
    z=zeta('AB',u0,u,v0,v); print('zAB vs conj(w(u0,v))w(u,v0):',z-np.conj(w(u0,v))*w(u,v0))
    detN=w(u0,v0)*w(u,v)-w(u0,v)*w(u,v0)
    print('detN vs (tau+sig)/4:',detN,(ddet(Tmat(u0,u),Tmat(v0,v))+ddet(Smat(u0,u),Smat(v0,v)))/4)
