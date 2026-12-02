# magic-basis normal form for (dA=2, dB=d): x_b = sqrt(lam_b) e_b ; Y arbitrary
import sys; sys.path.insert(0,'.')
import numpy as np
sx=np.array([[0,1],[1,0]],complex); sy=np.array([[0,-1j],[1j,0]]); sz=np.array([[1,0],[0,-1]],complex)
Emag=[np.eye(2)/np.sqrt(2),1j*sz/np.sqrt(2),1j*sy/np.sqrt(2),1j*sx/np.sqrt(2)]   # A x L matrices
eps=np.array([[0.,1.],[-1.,0.]])
def build(lam,Ymag):
    # lam: d weights; Ymag: 4 x d magic coords of Y slices. returns X,Y as (2*d x 2) with rows a*d+b
    d=len(lam); t=np.zeros((2,d,2),complex); u=np.zeros((2,d,2),complex)
    for b in range(d):
        if b<4: t[:,b,:]=np.sqrt(lam[b])*Emag[b]
        u[:,b,:]=sum(Ymag[i,b]*Emag[i] for i in range(4))
    return t.reshape(2*d,2),u.reshape(2*d,2)
def ellA(X,Y,d):
    C=X@Y.conj().T; T=C.reshape(2,d,2,d); trA=np.einsum('aiaj->ij',T)
    return np.vdot(C,C).real-np.vdot(trA,trA).real
def Tm(X,d): t=X.reshape(2,d,2); return np.einsum('ac,kl,abk,cdl->bd',eps,eps,t,t)
def Skl(X,d,k,l):
    t=X.reshape(2,d,2); return np.einsum('kl,ak,cl->ac',eps,t[:,k,:],t[:,l,:])-np.einsum('kl,ak,cl->ac',eps,t[:,l,:],t[:,k,:])
def dp(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
def mpair(k,l):
    if k==0: return l,(None)
    m=({1,2,3}-{k,l}).pop(); return m,None
if __name__=="__main__":
    rng=np.random.default_rng(0); d=3
    for it in range(3):
        lam=np.sort(rng.random(d))[::-1]; Ym=rng.standard_normal((4,d))+1j*rng.standard_normal((4,d))
        X,Y=build(lam,Ym); r=Ym
        w=np.array([lam.sum()/2-(lam[i] if i<d else 0) for i in range(4)])
        print('ellA',ellA(X,Y,d),' formula',sum(w[i]*np.linalg.norm(r[i])**2 for i in range(4)))
        print('Tx/2 = diag(lam)?',np.allclose(Tm(X,d)/2,np.diag(lam)),'  T_Y/2 vs YtY:',np.allclose(Tm(Y,d)/2,Ym.T@Ym/2),np.allclose(Tm(Y,d)/2,Ym.T@Ym))
        for (k,l) in [(0,1),(0,2),(1,2)]:
            v=0.5*abs(dp(Skl(X,d,k,l),Skl(Y,d,k,l)))
            m=l if k==0 else ({1,2,3}-{k,l}).pop(); i,j=[(2,3),(3,1),(1,2)][m-1]
            wd=lambda a,b:a[k]*b[l]-a[l]*b[k]
            zp=wd(r[0],r[m])+wd(r[i],r[j]); zm=wd(r[0],r[m])-wd(r[i],r[j])
            print('  pair',k,l,' 1/2|<S,S>|=%.6f'%v,' sqrt(lk ll)|z+|=%.6f |z-|=%.6f'%(np.sqrt(lam[k]*lam[l])*abs(zp),np.sqrt(lam[k]*lam[l])*abs(zm)))
