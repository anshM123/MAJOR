# Check every link of the proof of (FS) at (2,3) [PROOF.md Sec 2] in normal form, at the maximising unitaries and at random contractions.
import sys; sys.path.insert(0,"/home/user/MAJOR/lemma/agentAMAH3d")
import numpy as np
from nf23 import adj,tl,detp,sym_,nf_quant
from split23 import items, corr_matrix
e=np.array([[0.,1.],[-1.,0.]]); E2=np.eye(2)
def polar(M):  # unitary G with Re Tr(G M) = ||M||_1
    U,s,Vh=np.linalg.svd(M); return Vh.conj().T@U.conj().T
def chain(lam,Xs,xs,Ys,ys,G3=None,rng=None):
    K=len(Xs); L=np.diag([lam,1/lam]).astype(complex); Q=lambda T: -T@e
    Z,DU,DV,E0,E1,Mq=nf_quant(lam,Xs,xs,Ys,ys)
    target=np.linalg.svd(Z,compute_uv=False).sum()+0.25*np.linalg.svd(Mq,compute_uv=False).sum()
    # remix v-family so that ||Z||_1 is the diagonal sum
    G=polar(Z)            # Re Tr(G Z)=||Z||_1 ; Z[k,l]=Tr(X_k L Y_l^* L) antilinear in Y -> Y'_k = sum_l conj(G[l,k])... 
    # Re sum_kl G[l,k] Z[k,l] = Re sum_k Tr(X_k L (sum_l conj(G[l,k]) Y_l)^* L)
    Ysr=[sum(np.conj(G[l,k])*Ys[l] for l in range(K)) for k in range(K)]
    ysr=[sum(np.conj(G[l,k])*ys[l] for l in range(K)) for k in range(K)]
    Nm=corr_matrix(Xs,xs,L,Ysr,ysr)
    if G3 is None: G3=polar(Nm)
    val=np.real(np.trace(G3@Nm))+np.real(sum(np.trace(Xs[k]@L@Ysr[k].conj().T@L) for k in range(K)))
    T=items(L,Ysr,ysr)
    Tt=[[sum(G3[3*l+be,3*k+b]*T[l][be] for l in range(K) for be in range(3)) for b in range(3)] for k in range(K)]
    # f basis: eigenbasis of W = L Chat L
    Yh=[np.hstack([Y,y[:,None]]) for Y,y in zip(Ysr,ysr)]
    W=L@sum(A@A.conj().T for A in Yh)@L; kap,F=np.linalg.eigh(W); f=[F[:,0],F[:,1]]
    g=[e.T@f[0],e.T@f[1]]
    Ttp=[[sum(np.conj(g[c])[b]*Tt[k][b] for b in range(2)) for c in range(2)] for k in range(K)]   # T~'_{k,c}
    Ph=[]; Eh=[]; Nh=[]
    J=np.outer(f[0],f[0].conj())-np.outer(f[1],f[1].conj())
    def diagf(M): return sum((f[i].conj()@M@f[i])*np.outer(f[i],f[i].conj()) for i in range(2))
    for k in range(K):
        Zk=L@Ysr[k]@L
        Phi=Zk.conj().T+Q(Tt[k][2]); phi=Tt[k][0]@E2[0]+Tt[k][1]@E2[1]
        phi2=sum(Q(Ttp[k][c])@f[c] for c in range(2))
        assert np.allclose(phi,phi2), 'receiver change'
        Ek=(Zk.conj().T-diagf(Zk.conj().T))+diagf(Q(Tt[k][2]))
        etak=sum((f[c].conj()@Q(Ttp[k][c])@f[c])*f[c] for c in range(2))
        Ph.append(np.hstack([Phi,phi[:,None]])); Eh.append((Ek,etak)); Nh.append(np.hstack([Phi-Ek,(phi-etak)[:,None]]))
    Xh=[np.vstack([X,x[None,:]]) for X,x in zip(Xs,xs)]
    lin=np.real(sum(np.trace(Xh[k]@Ph[k]) for k in range(K)))
    out={}
    out['realise']=abs(lin-val)/max(1,abs(val)) if G3 is not None else 0
    out['target_eq']=abs(val-target)/target
    out['traceless']=max(abs(np.trace(E)) for E,_ in Eh)
    # D-cost identity (2,3)
    H=np.linalg.inv(L@L); Jc=np.linalg.inv(L)@J@L
    O2=sum(np.linalg.norm(L@Y@L-diagf(L@Y@L))**2 for Y in Ysr); de2=sum(abs(np.trace(Jc@Y))**2 for Y in Ysr); jy=sum(np.linalg.norm(Jc@y)**2 for y in ysr)
    out['Dcost_id']=abs(O2+0.5*de2+0.5*jy-DV)/DV
    Dsum=sum(np.linalg.norm(E)**2+2*np.linalg.norm(h)**2 for E,h in Eh)
    out['Dbudget_gap']=(DV-Dsum)/DV
    # energy
    en=sum(np.linalg.norm(f[i].conj()@Nh[k])**2/kap[i] for k in range(K) for i in range(2))
    out['Ebudget_gap']=(np.trace(L@L).real-en)/np.trace(L@L).real
    # row slot inequalities: y-items
    worst=9
    for i in range(2):
        j=1-i
        for y in ysr:
            ai=f[i].conj()@L@y
            for hb in [np.eye(2)]:
                s=sum(abs(f[i].conj()@Q(L@sym_(e@np.outer(hb[c],y))@L)@f[j])**2 for c in range(2))
                worst=min(worst,(np.linalg.norm(L@f[i])**2*abs(ai)**2-s)/(1e-300+np.linalg.norm(L@f[i])**2*np.linalg.norm(y)**2))
    out['yslot_gap']=worst
    # final inequality
    out['final_gap']=(np.sqrt(DU*DV)+np.sqrt(E0*E1)-target)/(np.sqrt(DU*DV)+np.sqrt(E0*E1))
    out['chain_gap']=(np.sqrt(DU)*np.sqrt(Dsum)+np.sqrt(E1)*np.sqrt(en)-lin)/max(1,abs(lin))
    return out
if __name__=='__main__':
    rng=np.random.default_rng(int(sys.argv[1])); n=int(sys.argv[2])
    c=lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s)
    agg={}
    for t in range(n):
        K=int(rng.integers(1,5)); lam=np.exp(1.5*rng.standard_normal())
        sc=lambda: 10**rng.uniform(-3,1)
        Xs=[c(2,2)*sc() for _ in range(K)]; xs=[c(2)*sc() for _ in range(K)]; Ys=[c(2,2)*sc() for _ in range(K)]; ys=[c(2)*sc() for _ in range(K)]
        if t%5==1: Xs=[np.eye(2)*c(1)[0]+1e-3*X for X in Xs]      # near u0
        if t%5==2: ys=[1e-4*y for y in ys]                           # near (2,2)
        if t%5==3: Ys=[Y@np.diag([1,0]) for Y in Ys]                 # rank-deficient
        G3=None
        if t%2==1:
            Q_,_=np.linalg.qr(c(3*K,3*K)); G3=Q_*rng.uniform(0.3,1)
        o=chain(lam,Xs,xs,Ys,ys,G3)
        for k,v in o.items():
            if k in ('target_eq',) and G3 is not None: continue
            agg.setdefault(k,[]).append(v)
    for k,v in agg.items():
        v=np.array(v); print('%-12s min %.3e  max %.3e'%(k,v.min(),v.max()))
