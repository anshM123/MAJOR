# d-general (argv[3]) assembly check (brute-force swap operators, 81x81): every link of Theorem 3 (PROOF.md Sec 3)
#  A-side: Z_A = sum_alpha Z_A^alpha ; FS at each A-plane ; pinching to plane pairs ; Cauchy-Schwarz
#  B-side: mirror ; AB: 9-block bound with mu_J=(tau_J+sigma_J)/4 ; final strong split and AMAH2(1)
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np
import itertools
d=int(sys.argv[3]) if len(sys.argv)>3 else 3; D=d*d
def perm_op(p):
    T=np.eye(D*D).reshape([d]*4+[D*D]); return T.transpose(list(p)+[4]).reshape(D*D,D*D)
I=np.eye(D*D); FA=perm_op((2,1,0,3)); FB=perm_op((0,3,2,1))
LS={'A':I-FA,'B':I-FB,'AB':(I-FA)@(I-FB)}
kr=lambda a,b: np.kron(a.ravel(),b.ravel())
eps=np.array([[0.,1.],[-1.,0.]])
nuc=lambda M: np.linalg.svd(M,compute_uv=False).sum()
fro=np.linalg.norm
def zeta(S,u0,u,v0,v): return np.vdot(kr(u0,v),LS[S]@kr(u,v0))
def En(S,x,y): return np.vdot(kr(x,y),LS[S]@kr(x,y)).real
def DA2(x,y): return 0.5*np.vdot(kr(x,y),(I-FA)@(I+FB)@kr(x,y)).real
def DB2(x,y): return 0.5*np.vdot(kr(x,y),(I+FA)@(I-FB)@kr(x,y)).real
def Smat(U0,U1): return U0@eps@U1.T-U1@eps@U0.T
def Tmat(U0,U1): return U0.T@eps@U1-U1.T@eps@U0
def ddet(S,S2): return np.trace(S)*np.trace(S2)-np.trace(S@S2)
def w(x,y): return np.einsum('ab,cd,ac,bd->',x,y,eps,eps)
PLs=[list(p) for p in itertools.combinations(range(d),2)]
def planes(R): return [R[:,p] for p in PLs]
def Mhat23(U0,V0,Us,Vs):   # (2,3) data, standard B-planes
    def Sm(A,B,p): return A[:,p]@eps@B[:,p].T-B[:,p]@eps@A[:,p].T
    return np.array([[ddet(Sm(U0,U,PLs[j]),Sm(V0,V,PLs[jj])) for V in Vs for jj in range(len(PLs))] for U in Us for j in range(len(PLs))])
def Fam23(U0,V0,Us,Vs):
    Pi=lambda X,Y: X.T@eps@Y; sym=lambda M:(M+M.T)/2
    Z=np.array([[np.vdot(Pi(U0,V),Pi(U,V0)) for V in Vs] for U in Us])
    DU=sum(fro(sym(Pi(U0,U)))**2 for U in Us); DV=sum(fro(sym(Pi(V0,V)))**2 for V in Vs)
    E0=fro(Pi(U0,V0))**2; E1=sum(fro(Pi(U,V))**2 for U in Us for V in Vs)
    return Z,DU,DV,E0,E1
def run(u0,v0,Us,Vs,RA,RB):
    K=len(Us); g={}
    Z={S:np.array([[zeta(S,u0,Us[k],v0,Vs[l]) for l in range(K)] for k in range(K)]) for S in LS}
    E0={S:En(S,u0,v0) for S in LS}; E1={S:sum(En(S,u,v) for u in Us for v in Vs) for S in LS}
    DAU=np.sqrt(sum(DA2(u0,u) for u in Us)); DAV=np.sqrt(sum(DA2(v0,v) for v in Vs))
    DBU=np.sqrt(sum(DB2(u0,u) for u in Us)); DBV=np.sqrt(sum(DB2(v0,v) for v in Vs))
    PA=planes(RA); PB=planes(RB)
    # ---- A side
    ZA=0; sigF=np.zeros((len(PLs),len(PLs))); lhsA=0; rhsA_terms=[]; dcheck=0
    for a in range(len(PLs)):
        c=lambda X: PA[a].conj().T@X      # (2,3) data
        Za,DUa,DVa,E0a,E1a=Fam23(c(u0),c(v0),[c(U) for U in Us],[c(V) for V in Vs])
        ZA=ZA+Za; dcheck+=0
        Mh=Mhat23(c(u0),c(v0),[c(U) for U in Us],[c(V) for V in Vs])
        rhs=np.sqrt(DUa*DVa)+np.sqrt(E0a*E1a)
        g.setdefault('FS',[]).append((rhs-nuc(Za)-nuc(Mh)/4)/rhs)
        pin=0
        for b in range(len(PLs)):
            cc=lambda X: PA[a].conj().T@X@PB[b].conj()
            sg=np.array([[ddet(Smat(cc(u0),cc(U)),Smat(cc(v0),cc(V))) for V in Vs] for U in Us])
            sigF[a,b]=fro(sg); pin+=nuc(sg)
        g.setdefault('pinch',[]).append((nuc(Mh)-pin)/max(nuc(Mh),1e-300))
        rhsA_terms.append((np.sqrt(DUa),np.sqrt(DVa),np.sqrt(E0a),np.sqrt(E1a)))
    g['ZA_decomp']=[fro(ZA-Z['A'])/max(1,fro(Z['A']))]
    t=np.array(rhsA_terms)
    g['DA_decomp']=[abs(np.sum(t[:,0]**2)-DAU**2)/DAU**2]
    g['CS_A']=[(DAU*DAV+np.sqrt(E0['A']*E1['A'])-(t[:,0]*t[:,1]).sum()-(t[:,2]*t[:,3]).sum())/(DAU*DAV+np.sqrt(E0['A']*E1['A']))]
    lhsA=nuc(Z['A'])+sigF.sum()/4; rA=DAU*DAV+np.sqrt(E0['A']*E1['A'])
    g['A_side']=[(rA-lhsA)/rA]
    # ---- B side (mirror: transpose)
    tauF=np.zeros((len(PLs),len(PLs)))
    for b in range(len(PLs)):
        c=lambda X: (X@PB[b].conj()).T     # (2,3) data with roles swapped
        Zb,DUb,DVb,E0b,E1b=Fam23(c(u0),c(v0),[c(U) for U in Us],[c(V) for V in Vs])
        Mh=Mhat23(c(u0),c(v0),[c(U) for U in Us],[c(V) for V in Vs])
        rhs=np.sqrt(DUb*DVb)+np.sqrt(E0b*E1b)
        g['FS'].append((rhs-nuc(Zb)-nuc(Mh)/4)/rhs)
        for a in range(len(PLs)):
            cc=lambda X: PA[a].conj().T@X@PB[b].conj()
            tu=np.array([[ddet(Tmat(cc(u0),cc(U)),Tmat(cc(v0),cc(V))) for V in Vs] for U in Us])
            tauF[a,b]=fro(tu)
    rB=DBU*DBV+np.sqrt(E0['B']*E1['B']); g['B_side']=[(rB-nuc(Z['B'])-tauF.sum()/4)/rB]
    # ---- AB
    ZAB=0; E0s=0; E1s=0; muF=0; muid=0; blk=9
    for a in range(len(PLs)):
        for b in range(len(PLs)):
            cc=lambda X: PA[a].conj().T@X@PB[b].conj()
            w00=w(cc(u0),cc(v0)); ak=np.array([w(cc(U),cc(v0)) for U in Us]); bl=np.array([w(cc(u0),cc(V)) for V in Vs])
            W1=np.array([[w(cc(U),cc(V)) for V in Vs] for U in Us])
            ZAB=ZAB+np.outer(ak,bl.conj()); E0s+=abs(w00)**2; E1s+=fro(W1)**2
            mu=w00*W1-np.outer(ak,bl)
            sg=np.array([[ddet(Smat(cc(u0),cc(U)),Smat(cc(v0),cc(V))) for V in Vs] for U in Us])
            tu=np.array([[ddet(Tmat(cc(u0),cc(U)),Tmat(cc(v0),cc(V))) for V in Vs] for U in Us])
            muid=max(muid,fro(mu-(tu+sg)/4)/max(1,fro(mu)))
            blk=min(blk,(abs(w00)*fro(W1)+fro(mu)-np.linalg.norm(ak)*np.linalg.norm(bl))/max(1e-300,abs(w00)*fro(W1)+fro(mu)))
            muF+=fro(mu)
    g['ZAB_decomp']=[fro(ZAB-Z['AB'])/max(1,fro(Z['AB']))]; g['EAB_decomp']=[abs(E0s-E0['AB'])+abs(E1s-E1['AB'])]
    g['mu_identity']=[muid]; g['AB_block']=[blk]
    rAB=np.sqrt(E0['AB']*E1['AB'])+muF; g['AB']=[(rAB-nuc(Z['AB']))/rAB]
    g['mu<=corr']=[(sigF.sum()/4+tauF.sum()/4-muF)/max(muF,1e-300)]
    split=DAU*DAV+DBU*DBV+sum(np.sqrt(E0[S]*E1[S]) for S in LS); lhs=sum(nuc(Z[S]) for S in LS)
    g['split']=[(split-lhs)/split]
    DU=np.sqrt(DAU**2+DBU**2); DV=np.sqrt(DAV**2+DBV**2)
    full=DU*DV+np.sqrt(sum(E0.values())*sum(E1.values()))
    g['AMAH1']=[(full-lhs)/full]
    g['DA2+DB2=D2']=[abs(DU**2-sum(np.linalg.norm(u0)**2*np.linalg.norm(u)**2-abs(np.vdot(u0,u))**2 for u in Us))/DU**2]
    return g
def haar(rng,n):
    Q,R=np.linalg.qr(rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))); return Q*np.diag(R)/abs(np.diag(R))
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2])
    C=lambda: rng.standard_normal((d,d))+1j*rng.standard_normal((d,d))
    agg={}
    for t in range(n):
        K=int(rng.integers(1,4)); u0,v0=C(),C()
        if t%4==1: v0=u0+0.05*C()
        Us=[C() for _ in range(K)]; Vs=[C() for _ in range(K)]
        if t%4==2: Us=[u0*rng.standard_normal()+0.2*U for U in Us]
        if t%4==3: u0=np.outer(C()[0],C()[1])+0.1*C()
        RA=haar(rng,d) if t%2 else np.eye(d); RB=haar(rng,d) if t%3 else np.eye(d)
        g=run(u0,v0,Us,Vs,RA,RB)
        for k,v in g.items(): agg.setdefault(k,[]).extend(v)
    for k,v in agg.items(): v=np.array(v); print('%-12s min %+.3e  max %+.3e'%(k,v.min(),v.max()))
