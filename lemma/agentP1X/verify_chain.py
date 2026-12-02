# step-by-step numerical check of the normal-form proof of W2 / W2d (hence P1x) at d=2
import sys; sys.path.insert(0,'.')
import numpy as np
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 0)
def sv(M): return np.linalg.svd(M,compute_uv=False)
def sym(M): return (M+M.T)/2
def wedge(a,b): return a[0]*b[1]-a[1]*b[0]
worst={k:np.inf for k in ['id_sum','id_diff','kyfan','step1','step4','step5','final_S','final_R']}
idw=0
for it in range(20000):
    c=rng.uniform(0,1); s=np.sqrt(1-c*c); lam2=np.array([1+c,1-c])   # = 2*lambda
    sc=rng.choice([1e-2,1,1e2],size=4)
    P,Q,R,U=[sc[k]*(rng.standard_normal(2)+1j*rng.standard_normal(2)) for k in range(4)]
    G=sym(np.outer(P,U))-sym(np.outer(Q,R)); mu=sv(G)
    muM=sv(sym(np.outer(P,U))); muN=sv(sym(np.outer(Q,R)))
    gam,w=abs(np.vdot(P,U)),abs(wedge(P,U)); gam2,w2=abs(np.vdot(Q,R)),abs(wedge(Q,R))
    nP,nQ,nR,nU=[np.linalg.norm(v) for v in (P,Q,R,U)]
    scale=(nP+nQ+nR+nU)**2
    idw=max(idw,abs(muM.sum()-nP*nU)/scale,abs(muM[0]-muM[1]-gam)/scale)
    # Ky Fan / von Neumann: sum lam_i mu_i(G) >= Re Tr(Lam V^T G V) for random unitary V
    Z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); V,_=np.linalg.qr(Z)
    worst['kyfan']=min(worst['kyfan'],(lam2@mu-np.trace(np.diag(lam2)@V.T@G@V).real)/scale)
    L0=nQ**2+nR**2-2*c*np.vdot(P,U).real+lam2@mu
    L1=nQ**2+nR**2-2*c*np.vdot(P,U).real+lam2@muM-lam2@muN
    L2=(nP*nU-c*gam)+(nQ**2+nR**2-nQ*nR-c*gam2)
    L3=s*(w+w2)
    worst['step1']=min(worst['step1'],(L0-L1)/scale)
    worst['step4']=min(worst['step4'],(L1-L2)/scale)
    worst['step5']=min(worst['step5'],(L2-L3)/scale)
    worst['final_S']=min(worst['final_S'],(L3-s*abs(wedge(P,U)-wedge(Q,R)))/scale)
    worst['final_R']=min(worst['final_R'],(L3-s*abs(wedge(P,U)+wedge(Q,R)))/scale)
worst.pop('id_sum'); worst.pop('id_diff')
print('identity errors (mu1+mu2=|P||U|, mu1-mu2=|<P,U>|):',idw)
for k,v in worst.items(): print('min normalised gap',k,v)
