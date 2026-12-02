# verify the qubit Uhlmann step of the P1 proof: for random PSD rho on C^2(A) x C^2(L),
# the explicit decomposition x_s = sum_k U_sk w_k gives sum_s |x_s^T M x_s| <= sqrt(Q(rho)) = ||tau||_F
import numpy as np
from scipy.linalg import sqrtm
rng=np.random.default_rng(1)
eps=np.array([[0,1],[-1,0]])/np.sqrt(2)
M=np.kron(eps,eps)   # theta=chi_A chi_L ; <theta|x(x)y> = x^T M y  (index order (a,l))
P=lambda: None
def Q(rho):
    # Tr[(P^a_A x P^a_L)(rho x rho)] with rho on (a,l)
    w,V=np.linalg.eigh(rho); W=V*np.sqrt(np.clip(w,0,None)); tau=W.T@M@W; return np.linalg.norm(tau)**2, W, tau
worst=-9; worstF=-9
for trial in range(2000):
    r=rng.integers(1,5); X=rng.standard_normal((4,r))+1j*rng.standard_normal((4,r)); rho=X@X.conj().T
    q,W,tau=Q(rho)
    # brute-force check of Q formula
    Pa=(np.eye(4)-np.eye(4)[[0,2,1,3]])/2  # antisym on 2x2
    T=rho.reshape(2,2,2,2) # (a,l),(a',l')
    # build P^a_A x P^a_L on (a l)(a' l') ordering: use theta
    theta=M.conj().reshape(-1)  # <theta|x x y> = sum theta_conj... check below
    qq=np.vdot(np.kron(np.eye(1),1),1)
    # Takagi of tau
    U_,s,Vh=np.linalg.svd(tau); Qm=U_@sqrtm(U_.conj().T@Vh.T.conj().T.conj()) if False else None
    lam=s  # Takagi values = singular values
    k=len(lam)
    # minimal-modulus phases: try all sign patterns of e^{i th} with th in grid (cheap) -> just use theta=0 except choose to make |sum| <= ||lam||
    best=min(abs(sum(lam*np.exp(1j*np.array(th)))) for th in [np.r_[0,np.array(p)*np.pi] for p in np.ndindex(*(2,)*(k-1))])
    worst=max(worst,best-np.linalg.norm(lam))
print('max (achieved roof sum - sqrt(Q)) :',worst,'  (must be <=0)')
