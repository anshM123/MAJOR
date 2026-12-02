# Checks for Theorem MID, the exact split identity, Corollary (equal t-profiles), D1-closed form for all frames,
# and the counterexample to the midpoint strengthening MIDX.
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(17)
def val(C,r,s):
    B=np.kron(I2,C); return 4*np.real(np.trace(B@r@B.conj().T@(0.5*np.eye(4)-s)))
def conjL(A,r): B=np.kron(I2,A); return B@r@B.conj().T
def randSL(sc):
    M=np.eye(2)+sc*(rng.standard_normal((2,2))+1j*rng.standard_normal((2,2))); return M/np.sqrt(np.linalg.det(M))
def hsqrt(Q):
    w,E=np.linalg.eigh((Q+Q.conj().T)/2); return E@np.diag(np.sqrt(w))@E.conj().T
e_split=0; e_trXY=0; e_sq=0; m_mid=9
for it in range(300):
    U=rand_frame(rng); V=rand_frame(rng); j=it%3
    r=rho_jL(frame_psi(U),j); s=rho_jL(frame_psi(V),j); C=randSL(rng.choice([0.2,1,4]))
    W,sv,Vh=np.linalg.svd(C); Vu=W@Vh; Vu=Vu/np.sqrt(np.linalg.det(Vu)); Q=Vu.conj().T@C   # C = Vu Q, Q>0 det 1
    A1=hsqrt(Q); A2=A1@Vu.conj().T                                                        # C = A2^+ A1
    e_sq=max(e_sq,np.abs(A2.conj().T@A1-C).max())
    X=conjL(A1,r); Yy=conjL(A2,s)
    # (i) Tr(rho^C sig) = Tr(X Y);  (ii) Tr(X^2) = Tr(rho^{A1^+A1} rho)
    e_trXY=max(e_trXY,abs(np.trace(conjL(C,r)@s)-np.trace(X@Yy)),abs(np.trace(X@X)-np.trace(conjL(A1.conj().T@A1,r)@r)))
    # exact split identity
    sp=conjL(Vu.conj().T,s)
    rhs=0.5*val(Q,r,r)+0.5*val(Q,sp,sp)+2*np.linalg.norm(conjL(A1,r-sp))**2
    e_split=max(e_split,abs(val(C,r,s)-rhs))
    # MID consequence for this C: val(C) >= 1/2(g_rr + g_ss) with closed forms
    lu=wootters_lams(r); lv=wootters_lams(s)
    m_mid=min(m_mid,val(C,r,s)-0.5*(2*lu.sum()**2-4*(lu**2).sum()+2*lv.sum()**2-4*(lv**2).sum()))
print('factorisation err %.1e, trace identities err %.1e, split identity err %.1e'%(e_sq,e_trXY,e_split))
print('MID at random C: min val(C) - (g_rr+g_ss)/2 = %.3e (>=0)'%m_mid)
# MID with exact g's (r-formula) on random pairs + families
mm=9
for it in range(300):
    U=rand_frame(rng); V=rand_frame(rng); fu=feats(U,U); fv=feats(V,V); f=feats(U,V)
    mm=min(mm,(f['g']-0.5*(fu['g']+fv['g'])).min())
for nm,(U,V) in fams().items():
    fu=feats(U,U); fv=feats(V,V); f=feats(U,V); mm=min(mm,(f['g']-0.5*(fu['g']+fv['g'])).min())
print('MID exact g: min g_j(U,V)-(g_j(UU)+g_j(VV))/2 = %.3e'%mm)
# closed form g(U,U) = 2F-4t for all frames incl. rank-deficient families
mc=0
for nm,(U,V) in fams().items():
    for W in (U,V):
        f=feats(W,W); mc=max(mc,np.abs(f['g']-(2*f['F']-4*f['t'])).max())
for it in range(100):
    U=rand_frame(rng); f=feats(U,U); mc=max(mc,np.abs(f['g']-(2*f['F']-4*f['t'])).max())
print('closed form |g(U,U)-(2F-4t)| max %.2e'%mc)
# attainment: min_q F(theta rho_+, rho_-) = F(rho, rho~) (grid + refine), incl. families
from scipy.optimize import minimize
ma=0
for it,W in enumerate([rand_frame(rng) for _ in range(20)]+[v[0] for v in fams().values()]):
    psi=frame_psi(W)
    for j in range(3):
        R=Rmat(psi,j); a=R[1:,0]; T=R[1:,1:]
        def Fq(p):
            q=p/np.linalg.norm(p); ap=a+T@q; am=a-T@q
            return 0.5*(1-ap@am+np.sqrt(max(0,1-ap@ap))*np.sqrt(max(0,1-am@am)))
        best=min(minimize(Fq,rng.standard_normal(3),method='Nelder-Mead',options={'xatol':1e-12,'fatol':1e-14,'maxiter':4000}).fun for _ in range(8))
        l=wootters_lams(rho_jL(psi,j)); ma=max(ma,abs(best-l.sum()**2))
print('attainment |min_q F(theta rho+,rho-) - F(rho,rho~)| max %.2e'%ma)
# Corollary: equal t-profiles (V = local unitary . U) => exc(U,V) >= (exc UU + exc VV)/2 >= 0
def haar2():
    Z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); Q,_=np.linalg.qr(Z); return Q
mc2=9
for it in range(200):
    U=rand_frame(rng); L=np.kron(np.kron(haar2(),haar2()),haar2()); V=[L@U[0],L@U[1]]
    f=feats(U,V); fu=feats(U,U); fv=feats(V,V)
    assert np.abs(f['t']-f['tp']).max()<1e-12
    mc2=min(mc2,f['exc']-0.5*(fu['exc']+fv['exc']))
print('equal-t pairs: min exc(U,V) - (exc UU+exc VV)/2 = %.3e'%mc2)
# MIDX counterexample
e=np.eye(8,dtype=complex); U=[e[0],e[3]]; V=[e[0],e[5]]
print('MIDX counterexample: exc(UV)=%.6f, exc(UU)=%.6f, exc(VV)=%.6f'%(feats(U,V)['exc'],feats(U,U)['exc'],feats(V,V)['exc']))
