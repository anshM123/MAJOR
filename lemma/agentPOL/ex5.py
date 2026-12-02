# check exact split identity  val_{rho sig}(VQ) = 1/2 val_rr(Q) + 1/2 val_{s's'}(Q) + 2||(rho-s')^{Q^1/2}||^2 ; and local-lemma variants
import sys,os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from feats import *
rng=np.random.default_rng(4)
def val(C,r,s):
    B=np.kron(I2,C); return 4*np.real(np.trace(B@r@B.conj().T@(0.5*np.eye(4)-s)))
def conjL(A,r): B=np.kron(I2,A); return B@r@B.conj().T
err=0
for it in range(100):
    U=rand_frame(rng); V=rand_frame(rng); j=it%3
    r=rho_jL(frame_psi(U),j); s=rho_jL(frame_psi(V),j)
    M=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); C=M/np.sqrt(np.linalg.det(M))
    W,sv,Vh=np.linalg.svd(C); Vu=W@Vh; Q=Vh.conj().T@np.diag(sv)@Vh   # C = Vu Q
    Vu=Vu/np.sqrt(np.linalg.det(Vu)); Q=Vu.conj().T@C
    w,E=np.linalg.eigh((Q+Q.conj().T)/2); Qh=E@np.diag(np.sqrt(w))@E.conj().T
    sp=conjL(Vu.conj().T,s)
    rhs=0.5*val(Q,r,r)+0.5*val(Q,sp,sp)+2*np.linalg.norm(conjL(Qh,r-sp))**2
    err=max(err,abs(val(C,r,s)-rhs))
print('split identity max err %.2e'%err)
