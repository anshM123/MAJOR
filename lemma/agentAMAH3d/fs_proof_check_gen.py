# Proof check of (FS) at (2,dB), dB = 2+m, general m: normal form vs. original definitions, then every link of the split.
import sys, itertools; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np
e=np.array([[0.,1.],[-1.,0.]]); E2=np.eye(2)
adj=lambda M: np.array([[M[1,1],-M[0,1]],[-M[1,0],M[0,0]]]); tl=lambda M: M-np.trace(M)/2*np.eye(2)
sym_=lambda M:(M+M.T)/2; detp=lambda S,T: np.trace(S)*np.trace(T)-np.trace(S@T)
nuc=lambda M: np.linalg.svd(M,compute_uv=False).sum(); fro=np.linalg.norm
def polar(M): U,s,Vh=np.linalg.svd(M); return Vh.conj().T@U.conj().T
def original(U0,V0,Us,Vs):
    dB=U0.shape[1]; Pi=lambda X,Y: X.T@e@Y
    Z=np.array([[np.vdot(Pi(U0,V),Pi(U,V0)) for V in Vs] for U in Us])
    DU=sum(fro(sym_(Pi(U0,U)))**2 for U in Us); DV=sum(fro(sym_(Pi(V0,V)))**2 for V in Vs)
    E0=fro(Pi(U0,V0))**2; E1=sum(fro(Pi(U,V))**2 for U in Us for V in Vs)
    PL=list(itertools.combinations(range(dB),2)); Sm=lambda A,B,p: A[:,p]@e@B[:,p].T-B[:,p]@e@A[:,p].T
    M=np.array([[detp(Sm(U0,U,list(p)),Sm(V0,V,list(q))) for V in Vs for q in PL] for U in Us for p in PL])
    return Z,DU,DV,E0,E1,M
def check(lam,Xs,xs,Ys,ys,G3mode,rng):
    K=len(Xs); m=xs[0].shape[1]; L=np.diag([lam,1/lam]).astype(complex); Q=lambda T: -T@e
    U0=np.hstack([np.eye(2),np.zeros((2,m))]); V0=np.hstack([L,np.zeros((2,m))])
    Us=[np.hstack([adj(X),e@x]) for X,x in zip(Xs,xs)]; Vs=[np.hstack([L@Y,L@y]) for Y,y in zip(Ys,ys)]
    Z,DU,DV,E0,E1,Mq=original(U0,V0,Us,Vs)
    o={}
    # normal-form formulas
    Xh=[np.vstack([X,x.T]) for X,x in zip(Xs,xs)]; Yh=[np.hstack([Y,y]) for Y,y in zip(Ys,ys)]
    o['nf_E1']=abs(E1-sum(fro(A@L@B)**2 for A in Xh for B in Yh))/E1
    o['nf_DU']=abs(DU-sum(fro(tl(X))**2+0.5*fro(x)**2 for X,x in zip(Xs,xs)))/DU
    o['nf_DV']=abs(DV-sum(fro(tl(Y))**2+0.5*fro(y)**2 for Y,y in zip(Ys,ys)))/DV
    o['nf_Z']=fro(Z-np.array([[np.trace(X@L@Y.conj().T@L) for Y in Ys] for X in Xs]))/max(1,fro(Z))
    target=nuc(Z)+0.25*nuc(Mq)
    G=polar(Z)
    Ysr=[sum(np.conj(G[l,k])*Ys[l] for l in range(K)) for k in range(K)]; ysr=[sum(np.conj(G[l,k])*ys[l] for l in range(K)) for k in range(K)]
    # items: index (l,beta) beta in {2} u {(c',r)}
    it=[]; 
    for l in range(K):
        it.append(L@tl(Ysr[l])@e@L)
        for r in range(m):
            for cp in range(2): it.append(L@sym_(e@np.outer(E2[cp],ysr[l][:,r]))@L)
    nI=len(it); per=1+2*m
    # receivers: (k,2) -> pairing Tr(X Q(T)); (k,b,r) -> x_r^T T e_b
    Nm=np.zeros((nI,nI),complex)
    for k in range(K):
        for be in range(nI):
            Nm[k*per,be]=np.trace(Xs[k]@Q(it[be]))
            for r in range(m):
                for b in range(2): Nm[k*per+1+2*r+b,be]=xs[k][:,r]@it[be]@E2[b]
    o['corr_const']=abs(nuc(Nm)-0.25*nuc(Mq))/max(1e-300,nuc(Mq))
    if G3mode=='polar': G3=polar(Nm)
    else:
        Qr,_=np.linalg.qr(rng.standard_normal((nI,nI))+1j*rng.standard_normal((nI,nI))); G3=Qr*rng.uniform(0.2,1)
    val=np.real(np.trace(G3@Nm))+np.real(sum(np.trace(Xs[k]@L@Ysr[k].conj().T@L) for k in range(K)))
    if G3mode=='polar': o['realise']=abs(val-target)/target
    Tt=lambda k,rec: sum(G3[be,k*per+rec]*it[be] for be in range(nI))
    Yhr=[np.hstack([Y,y]) for Y,y in zip(Ysr,ysr)]
    W=L@sum(A@A.conj().T for A in Yhr)@L; kap,F=np.linalg.eigh(W); f=[F[:,0],F[:,1]]; g=[e.T@f[0],e.T@f[1]]
    J=np.outer(f[0],f[0].conj())-np.outer(f[1],f[1].conj())
    diagf=lambda M: sum((f[i].conj()@M@f[i])*np.outer(f[i],f[i].conj()) for i in range(2))
    lin=0; Dsum=0; en=0
    for k in range(K):
        Zk=L@Ysr[k]@L; Q2=Q(Tt(k,0))
        Phi=Zk.conj().T+Q2
        phi=np.stack([sum(Tt(k,1+2*r+b)@E2[b] for b in range(2)) for r in range(m)],axis=1)   # 2 x m
        # receiver change to g_c: T'_{k,c,r} = sum_b conj(g_c)_b T_{k,b,r}
        Tp=[[sum(np.conj(g[c])[b]*Tt(k,1+2*r+b) for b in range(2)) for c in range(2)] for r in range(m)]
        phi2=np.stack([sum(Q(Tp[r][c])@f[c] for c in range(2)) for r in range(m)],axis=1)
        o['recv']=max(o.get('recv',0),fro(phi-phi2)/max(1,fro(phi)))
        Ek=(Zk.conj().T-diagf(Zk.conj().T))+diagf(Q2)
        eta=np.stack([sum((f[c].conj()@Q(Tp[r][c])@f[c])*f[c] for c in range(2)) for r in range(m)],axis=1)
        o['traceless']=max(o.get('traceless',0),abs(np.trace(Ek))/max(1,fro(Ek)))
        Nh=np.hstack([Phi-Ek,phi-eta])
        lin+=np.real(np.trace(Xh[k]@np.hstack([Phi,phi])))
        Dsum+=fro(Ek)**2+2*fro(eta)**2
        for i in range(2):
            if kap[i]>1e-12*kap.max(): en+=fro(f[i].conj()@Nh)**2/kap[i]
            else: o['zero_row']=max(o.get('zero_row',0),fro(f[i].conj()@Nh)/max(1,fro(Nh)))
    o['lin=val']=abs(lin-val)/max(1,abs(val))
    Jc=np.linalg.inv(L)@J@L
    o['Dcost_id']=abs(sum(fro(L@Y@L-diagf(L@Y@L))**2+0.5*abs(np.trace(Jc@Y))**2+0.5*fro(Jc@y)**2 for Y,y in zip(Ysr,ysr))-DV)/DV
    o['Dbudget']=(DV-Dsum)/DV
    o['Ebudget']=(np.trace(L@L).real-en)/np.trace(L@L).real
    o['chain']=(np.sqrt(DU*Dsum)+np.sqrt(E1*en)-lin)/max(1,abs(lin))
    o['FS']=(np.sqrt(DU*DV)+np.sqrt(E0*E1)-target)/(np.sqrt(DU*DV)+np.sqrt(E0*E1))
    return o
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2]); m=int(sys.argv[3])
    c=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s)
    agg={}
    for t in range(n):
        K=int(rng.integers(1,5)); lam=np.exp(1.5*rng.standard_normal()); sc=lambda: 10**rng.uniform(-2,1)
        Xs=[c(2,2)*sc() for _ in range(K)]; xs=[c(2,m)*sc() for _ in range(K)]; Ys=[c(2,2)*sc() for _ in range(K)]; ys=[c(2,m)*sc() for _ in range(K)]
        if t%5==1: Xs=[np.eye(2)*c(1)[0]+1e-3*X for X in Xs]
        if t%5==2: ys=[1e-4*y for y in ys]
        if t%5==3: Ys=[Y@np.diag([1,0]) for Y in Ys]; ys=[y*0 for y in ys] if t%10==3 else ys
        o=check(lam,Xs,xs,Ys,ys,'polar' if t%2==0 else 'rand',rng)
        for k,v in o.items(): agg.setdefault(k,[]).append(v)
    print('m =',m,' (dB=%d)'%(m+2))
    for k,v in agg.items(): v=np.array(v); print('  %-11s min %+.3e  max %+.3e'%(k,v.min(),v.max()))
