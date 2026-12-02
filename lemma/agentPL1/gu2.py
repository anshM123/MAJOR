# GU structure: m_S(X,Y) = min_{W in U(2)} ell_S(X W Y^dag) = lambda_min of real 4x4 matrix
import sys; sys.path.insert(0,'.')
import numpy as np; from pl import *
Qb=np.array([[1,0,0,1],[1j,0,0,-1j],[0,-1,1,0],[0,1j,1j,0]]).T  # columns q_k = vec(W) row-major
def Lmat(X,Y,d,S):
    n=d*d; ops=[]
    for i in range(2):
        for j in range(2):
            ops.append(np.outer(X[:,i],Y[:,j].conj()))
    L=np.zeros((4,4),complex)
    for a in range(4):
        for b in range(4):
            # polarised ell: ell(A,B) = (ell(A+B)-ell(A-B) - i ell(A+iB) + i ell(A-iB))/4 -> <A,Theta B>
            A,B=ops[a],ops[b]
            L[a,b]=(ell(A+B,d,S)-ell(A-B,d,S)-1j*ell(A+1j*B,d,S)+1j*ell(A-1j*B,d,S))/4
    return L
def mS(X,Y,d,S):
    L=Lmat(X,Y,d,S); R=(Qb.conj().T@L@Qb).real   # normalise: unit quaternion <-> W in SU(2), ||q||^2=2
    return np.linalg.eigvalsh(R)[0]
def Dx(X): return np.sqrt(max(np.linalg.det(X.conj().T@X).real,0))
if __name__=="__main__":
    rng=np.random.default_rng(0); d=2; n=4
    J=np.kron(np.array([[0,-1j],[1j,0]]),np.array([[0,-1j],[1j,0]])).real
    for t in range(5):
        X=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2)); Y=rng.standard_normal((n,2))+1j*rng.standard_normal((n,2))
        mA,mB,mAB=[mS(X,Y,d,S) for S in ['A','B','AB']]
        beta=X.T@J@Y
        # brute check of mAB via random unitaries
        best=9e9
        for k in range(3000):
            Z=rng.standard_normal((2,2))+1j*rng.standard_normal((2,2)); W,_=np.linalg.qr(Z)
            best=min(best,ell(X@W@Y.conj().T,d,'AB'))
        print('mAB %.4f  -2|det beta| %.4f  brute %.4f   GU slack %.4f'%(mAB,-2*abs(np.linalg.det(beta)),best, mA+mB+mAB+2*Dx(X)*Dx(Y)))
