# Pointwise checks of the lemmas in PROOF.md Sec 1 (normal form, item identities, covariance)
import sys, itertools; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np
from fs_proof_check_gen import original, adj, tl, sym_, detp, nuc, fro
e=np.array([[0.,1.],[-1.,0.]]); E2=np.eye(2); Q=lambda T: -T@e
rng=np.random.default_rng(7); c=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s)
def haar(n):
    A,R=np.linalg.qr(c(n,n)); return A*np.diag(R)/abs(np.diag(R))
worst={}
def upd(k,v): worst[k]=max(worst.get(k,0),v)
for t in range(300):
    m=int(rng.integers(1,4)); dB=m+2; K=int(rng.integers(1,4)); lam=np.exp(rng.standard_normal()); L=np.diag([lam,1/lam]).astype(complex)
    Xs=[c(2,2) for _ in range(K)]; xs=[c(2,m) for _ in range(K)]; Ys=[c(2,2) for _ in range(K)]; ys=[c(2,m) for _ in range(K)]
    U0=np.hstack([np.eye(2),np.zeros((2,m))]); V0=np.hstack([L,np.zeros((2,m))])
    Us=[np.hstack([adj(X),e@x]) for X,x in zip(Xs,xs)]; Vs=[np.hstack([L@Y,L@y]) for Y,y in zip(Ys,ys)]
    Z,DU,DV,E0,E1,M=original(U0,V0,Us,Vs)
    # (a) entrywise: <S_u(beta),S_v(beta')>_det = 4 N up to plane orientation signs (u-plane {0,1}<->'.', {b,2+r}<->(b,r))
    PL=list(itertools.combinations(range(dB),2))
    def Su(X,x,p):
        if p==(0,1): return -2*tl(X)@e
        if p[0]<2 and p[1]>=2: return 2*e@sym_(np.outer(E2[p[0]],x[:,p[1]-2]))@e.T
        return np.zeros((2,2))
    def Sv(Y,y,p):
        if p==(0,1): return 2*L@tl(Y)@e@L
        if p[0]<2 and p[1]>=2: return 2*L@sym_(e@np.outer(E2[p[0]],y[:,p[1]-2]))@L
        return np.zeros((2,2))
    # 4N in the item/receiver labelling: u-row (k,'.') <-> plane (0,1); u-row (k,(b,r)) <-> plane (1-b,2+r); same for v
    def lab(p): return ('.',) if p==(0,1) else ((1-p[0],p[1]-2) if (p[0]<2 and p[1]>=2) else None)
    def N4(X,x,Y,y,pu,pv):
        lu,lv=lab(pu),lab(pv)
        if lu is None or lv is None: return 0
        T=L@tl(Y)@e@L if lv==('.',) else L@sym_(e@np.outer(E2[lv[0]],y[:,lv[1]]))@L
        return 4*(np.trace(X@Q(T)) if lu==('.',) else x[:,lu[1]]@T@E2[lu[0]])
    Mf=np.array([[N4(X,x,Y,y,p,q) for Y,y in zip(Ys,ys) for q in PL] for X,x in zip(Xs,xs) for p in PL])
    msk=abs(Mf)>1e-9*abs(Mf).max(); R=np.where(msk,M/np.where(msk,Mf,1),0)
    upd('(a) |Mhat| = 4|N| entrywise',fro(abs(M)-abs(Mf))/fro(M))
    rr=np.sign(R.real.sum(1)+1e-300); cc_=np.sign((R*rr[:,None]).real.sum(0)+1e-300)
    upd('(a) Mhat = D1 (4N) D2, D_i = diag(+-1)',fro(M-rr[:,None]*Mf*cc_[None,:])/fro(M))
    # 4N: rows/cols
    for X,x in zip(Xs,xs):
        for Y,y in zip(Ys,ys):
            T=L@tl(Y)@e@L
            upd('(a2) <Su(.),Sv(.)> = 4Tr(X Q(T))',abs(detp(Su(X,x,(0,1)),Sv(Y,y,(0,1)))-4*np.trace(X@Q(T)))/fro(M))
            for b in range(2):
                for r in range(m):
                    Tb=L@sym_(e@np.outer(E2[b],y[:,r]))@L
                    upd('(a3) <Su(b,r),Sv(b,r)> = 4 x_r^T T e_b',abs(detp(Su(X,x,(b,2+r)),Sv(Y,y,(b,2+r)))-4*x[:,r]@Tb@E2[b])/fro(M))
                    upd('(a4) <Su(.),Sv(b,r)> = 4Tr(XQ(T))',abs(detp(Su(X,x,(0,1)),Sv(Y,y,(b,2+r)))-4*np.trace(X@Q(Tb)))/fro(M))
    # item identities in an arbitrary f basis and arbitrary ONB h
    F=haar(2); f=[F[:,0],F[:,1]]; J=np.outer(f[0],f[0].conj())-np.outer(f[1],f[1].conj()); Jc=np.linalg.inv(L)@J@L
    Hh=haar(2); h=[Hh[:,0],Hh[:,1]]
    Y=Ys[0]; y=ys[0][:,0]
    T=L@tl(Y)@e@L
    upd('(d) Q(T_.)=L Y0 L^-1',fro(Q(T)-L@tl(Y)@np.linalg.inv(L))/fro(T))
    upd('(d2) Tr(J Q(T_.)) = Tr(Jc Y)',abs(np.trace(J@Q(T))-np.trace(Jc@Y))/fro(T))
    for i in range(2):
        j=1-i
        Ty=[L@sym_(e@np.outer(h[cc],y))@L for cc in range(2)]
        lhs=sum(abs(f[i].conj()@Q(Tc)@f[j])**2 for Tc in Ty); rhs=fro(L@f[i])**2*abs(f[i].conj()@L@y)**2
        upd('(c) sum_c |Q(T_c)_ij|^2 = |Lf_i|^2 |f_i^* L y|^2',abs(lhs-rhs)/fro(y)**2/fro(L)**4)
        upd('(c2) (ZH)_ij = <v_hat, (L^-1 f_j,0)>',abs(f[i].conj()@Q(T)@f[j]-f[i].conj()@L@Y@np.linalg.inv(L)@f[j])/fro(T))
        upd('equal norms |Lf_i|=|L^-1 f_j|',abs(fro(L@f[i])-fro(np.linalg.inv(L)@f[j])))
    dsum=sum(abs(np.trace(J@Q(L@sym_(e@np.outer(h[cc],y))@L)))**2 for cc in range(2))
    upd('(b) sum_c |d(T_c)|^2 = |Jc y|^2',abs(dsum-fro(Jc@y)**2)/fro(y)**2/fro(L)**4)
    for cc in range(2): upd('(b2) d(T_c) = -h_c^T Jc y',abs(np.trace(J@Q(L@sym_(e@np.outer(h[cc],y))@L))+h[cc]@Jc@y)/fro(y)/fro(L)**2)
    Tg=c(2,2); Tg=Tg+Tg.T
    for cc in range(2): upd('(e) T g_c = Q(T) f_c, g_c=e^T f_c',fro(Tg@(e.T@f[cc])-Q(Tg)@f[cc])/fro(Tg))
    upd('traceless Q(sym)',abs(np.trace(Q(Tg)))/fro(Tg))
    # (f) covariance: M in GL(2) acting on A, O,O' unitary on B (independent), rescaling
    Mg=c(2,2); O=haar(dB); Op=haar(dB)
    Z2,DU2,DV2,E02,E12,M2=original(Mg@U0@O,Mg@V0@Op,[Mg@U@O for U in Us],[Mg@V@Op for V in Vs])
    s=abs(np.linalg.det(Mg))**2
    upd('(f) cov: ||Z||_1',abs(nuc(Z2)-s*nuc(Z))/(s*nuc(Z))); upd('(f) cov: ||Mhat||_1',abs(nuc(M2)-s*nuc(M))/(s*nuc(M)))
    upd('(f) cov: D,E',max(abs(np.sqrt(DU2*DV2)-s*np.sqrt(DU*DV))/(s*np.sqrt(DU*DV)),abs(np.sqrt(E02*E12)-s*np.sqrt(E0*E1))/(s*np.sqrt(E0*E1))))
for k,v in worst.items(): print('%-48s max rel err %.2e'%(k,v))
