# Two-point Uhlmann decomposition (Problem P) and the single-plane lemma P1x(2,3)
import sys; sys.path.insert(0,'.')
import numpy as np
eps=np.array([[0.,1.],[-1.,0.]])
def twopoint(G):
    """G: 3x3 complex symmetric (in a B-frame where the plane is e0^e1). Returns V_+, V_- (3x2) with
       V+V+^ + V-V-^ = I, L2(V+)+L2(V-) = e0^e1, ||V+^T G V+|| + ||V-^T G V-|| <= ||G||."""
    g02,g12,g22=G[0,2],G[1,2],G[2,2]; G01=G[:2,:2]
    a,b=abs(g02),abs(g12); n=np.hypot(a,b)
    if n<1e-15: al,be=1/np.sqrt(2),1/np.sqrt(2)
    else: al,be=b/n,a/n
    # relative phase: make al*g12 and be*g02 opposite in phase
    ph_al=0.0; ph_be=(np.angle(g12) - np.angle(g02) + np.pi) if n>1e-15 else 0.0
    w=np.array([al*np.exp(1j*ph_al), be*np.exp(1j*ph_be)])
    # global phase: make Re(g22 w^T conj(G01) w) <= 0
    q=g22*(w@np.conj(G01)@w)
    if abs(q)>1e-15: w=w*np.exp(1j*(np.pi-np.angle(q))/2)
    al,be=w
    e0,e1,e2=np.eye(3)
    Vp=np.column_stack([e0+al*e2,e1+be*e2])/np.sqrt(2); Vm=np.column_stack([e0-al*e2,e1-be*e2])/np.sqrt(2)
    return Vp,Vm
def wedge(V):
    a,b=V[:,0],V[:,1]; return np.array([a[0]*b[1]-a[1]*b[0],a[0]*b[2]-a[2]*b[0],a[1]*b[2]-a[2]*b[1]])
# --- tensors (dA=2, dB=3, L=2): X is 6x2, rows a*3+b
def ellA(X,Y,dB):
    C=X@Y.conj().T; T=C.reshape(2,dB,2,dB); trA=np.einsum('aiaj->ij',T)
    return np.vdot(C,C).real-np.vdot(trA,trA).real
def Tm(X,dB): t=X.reshape(2,dB,2); return np.einsum('ac,kl,abk,cdl->bd',eps,eps,t,t)
def S2(X): t=X.reshape(2,2,2); return np.einsum('bd,kl,abk,cdl->ac',eps,eps,t,t)
def dp(S,Sp): return np.trace(S)*np.trace(Sp)-np.trace(S@Sp)
def applyK(X,K):  # K: (new dB) x 3 acting on B
    t=X.reshape(2,3,2); return np.einsum('cb,abk->ack',K,t).reshape(2*K.shape[0],2)
def randU(rng,n): return np.linalg.qr(rng.standard_normal((n,n))+1j*rng.standard_normal((n,n)))[0]
if __name__=="__main__":
    rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
    worst={'resolution':0,'wedge':0,'Tsum_excess':-np.inf,'ellA_sum':0,'lemma_slack':np.inf,'chain_slack':np.inf}
    for it in range(3000):
        A=rng.standard_normal((3,3))+1j*rng.standard_normal((3,3)); G=A+A.T
        if it%3==1: G[0,2]=G[2,0]=0
        if it%3==2: G[2,2]=0
        Vp,Vm=twopoint(G)
        worst['resolution']=max(worst['resolution'],np.abs(Vp@Vp.conj().T+Vm@Vm.conj().T-np.eye(3)).max())
        worst['wedge']=max(worst['wedge'],np.abs(wedge(Vp)+wedge(Vm)-np.array([1,0,0])).max())
        worst['Tsum_excess']=max(worst['Tsum_excess'],(np.linalg.norm(Vp.T@G@Vp)+np.linalg.norm(Vm.T@G@Vm)-np.linalg.norm(G))/np.linalg.norm(G))
        # single-plane lemma with random planes for X and Y
        X=rng.standard_normal((6,2))+1j*rng.standard_normal((6,2)); Y=rng.standard_normal((6,2))+1j*rng.standard_normal((6,2))
        WX,WY=randU(rng,3),randU(rng,3)          # rows of W: new basis f_b ; plane = f0^f1
        Xr,Yr=applyK(X,WX),applyK(Y,WY)          # same operator class, B rotated
        Px=twopoint(Tm(Xr,3)); Py=twopoint(Tm(Yr,3))
        Xp=[applyK(Xr,V.T) for V in Px]; Yp=[applyK(Yr,V.T) for V in Py]
        tot=sum(ellA(a,b,2) for a in Xp for b in Yp)
        worst['ellA_sum']=max(worst['ellA_sum'],abs(tot-ellA(X,Y,3))/abs(ellA(X,Y,3)))
        SX=S2(applyK(Xr,np.eye(3)[:2])); SY=S2(applyK(Yr,np.eye(3)[:2]))
        sc=np.linalg.norm(X)**2*np.linalg.norm(Y)**2
        rhs=-0.5*np.linalg.norm(Tm(X,3))*np.linalg.norm(Tm(Y,3))+0.5*abs(dp(SX,SY))
        worst['lemma_slack']=min(worst['lemma_slack'],(ellA(X,Y,3)-rhs)/sc)
        # chain: sum of d=2 P1x bounds over the 4 pairs >= rhs
        chain=sum(-0.5*np.linalg.norm(Tm(a,2))*np.linalg.norm(Tm(b,2))+0.5*abs(dp(S2(a),S2(b))) for a in Xp for b in Yp)
        worst['chain_slack']=min(worst['chain_slack'],(chain-rhs)/sc, (tot-chain)/sc)
    for k,v in worst.items(): print(k,v)
