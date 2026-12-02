import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
rng=np.random.default_rng(0)
# n=1: E in magic basis
n=1; Y=np.zeros((2,2,2,2)); 
eps=np.array([[0,1],[-1,0]]); Y = np.einsum('ab,cd->abcd',eps,eps); P = Y.transpose(0,2,1,3).reshape(4,4)
print(np.round(to_magic(P,1),6))
for n in (2,3):
    B=basis(n); P=rand_psi(n,rng); T=to_magic(P,n)
    print(n, F(P,B,n), Fm(T,n), 'sym err', np.abs(T-T.T).max())
# per-site u-swap superoperator in magic basis
n=1; Mg=magic(1); tau=np.zeros((16,16),complex)
for k in range(16):
    K=np.zeros(16,complex); K[k]=1; K=K.reshape(4,4)
    Psi = Mg.conj()@K@Mg.conj().T; Y=toY(Psi); Y2 = Y.transpose(1,0,2,3)
    P2 = Y2.transpose(0,2,1,3).reshape(4,4); tau[:,k]=(Mg.T@P2@Mg).reshape(16)
print(np.round(tau.real,3)); print('imag',np.abs(tau.imag).max())
