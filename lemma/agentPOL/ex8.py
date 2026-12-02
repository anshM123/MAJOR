# DIST: 2 sum_j inf_{V in SU2, A in SL2} ||(rho_j - sig_j^V)^A||^2 >= R_sum = sum_j (D_j-D'_j)^2 - 3(X-X')^2
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
from scipy.optimize import minimize
rng=np.random.default_rng(13)
def su2(p):
    a=p/np.linalg.norm(p); return np.array([[a[0]+1j*a[3],a[2]+1j*a[1]],[-a[2]+1j*a[1],a[0]-1j*a[3]]])
def delta(r,s,nst=5):
    best=9
    for _ in range(nst):
        def f(p):
            M=(p[:4]+1j*p[4:8]).reshape(2,2); d=np.linalg.det(M)
            if abs(d)<1e-9: return 1e6
            A=M/np.sqrt(d); V=su2(p[8:12]); B=np.kron(I2,A); W=np.kron(I2,V)
            Z=r-W@s@W.conj().T; return np.linalg.norm(B@Z@B.conj().T)**2
        res=minimize(f,np.r_[1,0,0,1,0,0,0,0,1,0,0,0]+0.5*rng.standard_normal(12),method='BFGS'); best=min(best,res.fun)
    return best
def test(U,V):
    f=feats(U,V); pu=frame_psi(U); pv=frame_psi(V)
    d=np.array([delta(rho_jL(pu,j),rho_jL(pv,j)) for j in range(3)])
    R=((f['DU']-f['DV'])**2).sum()-3*(f['XU']-f['XV'])**2
    fu=feats(U,U); fv=feats(V,V); base=f['g']-0.5*(fu['g']+fv['g'])
    return 2*d.sum()-R, 2*d, base, R
for nm,(U,V) in fams().items():
    s,d2,b,R=test(U,V); print('%-12s DIST slack %.4f  2delta'%(nm,s),np.round(d2,4),' base',np.round(b,4),' R %.4f'%R)
mn=9
for it in range(40):
    U=rand_frame(rng); V=rand_frame(rng) if it%2 else orthf([U[0]+0.3*rand_frame(rng)[0],U[1]+0.3*rand_frame(rng)[1]])
    s,_,_,_=test(U,V); mn=min(mn,s)
print('random min DIST slack %.4f'%mn)
