import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(8)
def val(C,r,s):
    B=np.kron(I2,C); return 4*np.real(np.trace(B@r@B.conj().T@(0.5*np.eye(4)-s)))
def conjL(A,r): B=np.kron(I2,A); return B@r@B.conj().T
def pieces(U,V,j):
    pu=frame_psi(U); pv=frame_psi(V); r=rho_jL(pu,j); s=rho_jL(pv,j)
    g,C=ginf(r,s,rng,nst=6)
    W,sv,Vh=np.linalg.svd(C); Vu=W@Vh; Vu=Vu/np.sqrt(np.linalg.det(Vu)); Q=Vu.conj().T@C; Q=(Q+Q.conj().T)/2
    w,E=np.linalg.eigh(Q); Qh=E@np.diag(np.sqrt(np.clip(w,0,None)))@E.conj().T
    sp=conjL(Vu.conj().T,s)
    lu=wootters_lams(r); lv=wootters_lams(s); gr=2*lu.sum()**2-4*(lu**2).sum(); gs=2*lv.sum()**2-4*(lv**2).sum()
    s1=val(Q,r,r)-gr; s2=val(Q,sp,sp)-gs; Z=conjL(Qh,r-sp); dist=2*np.linalg.norm(Z)**2
    Zt=SS@Z.conj()@SS; inv=2*np.real(np.trace(Z@Zt))
    DU,XU,_=comps(pu); DV,XV,_=comps(pv); rhs=(DU[j]-DV[j])**2-(XU-XV)**2
    return dict(g=g,base=g-0.5*(gr+gs),s1=s1/2,s2=s2/2,dist=dist,inv=inv,rhs=rhs,Q=np.linalg.eigvalsh(Q))
np.set_printoptions(precision=4,suppress=True)
x=np.load('adv_site_3.npy')
def frm(p):
    Z=(p[:16]+1j*p[16:32]).reshape(8,2); Q,_=np.linalg.qr(Z); return [Q[:,0],Q[:,1]]
P=pieces(frm(x[:32]),frm(x[32:64]),0); print('adv tight:',{k:np.round(v,5) for k,v in P.items()})
for it in range(6):
    U=rand_frame(rng); V=rand_frame(rng); P=pieces(U,V,0); print({k:np.round(v,4) for k,v in P.items()})
