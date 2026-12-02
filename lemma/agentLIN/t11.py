import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
np.set_printoptions(precision=3, suppress=True, linewidth=160)
pts = np.load('../agentG3Q/n2_tight.npy')
def polar_sym(M):
    U, s, Vh = np.linalg.svd(M); return (U @ Vh).conj()   # Tr(M Z) = ||M||_1 with Z = conj(U Vh)? check
def tak(M):
    U,sv,Vh = np.linalg.svd(M); x = Vh[0].conj(); v = x@M@x; return x*np.exp(-1j*np.angle(v)/2)
E00 = np.zeros((4,4)); E00[0,0]=1
for Psi in pts[:2]:
    T = to_magic(Psi,2); T4 = T.reshape(4,4,4,4); P = T4[0,:,0,:]; Q = T4[:,0,:,0]; c = T[0,0]
    Z0 = polar_sym(T); Z1 = polar_sym(P); Z2 = polar_sym(Q); z12 = np.exp(-1j*np.angle(c))
    print('check Tr(TZ0)-||T||_1', np.trace(T@Z0) - np.linalg.svd(T,compute_uv=False).sum(), ' sym', np.abs(Z0-Z0.T).max())
    x = tak(T); y = tak(P); z = tak(Q); w = 1/z12  # phase: x^T T x >0 ; c*w... 
    X = x.reshape(4,4)
    Z04 = Z0.reshape(4,4,4,4)
    Tr1 = np.einsum('ijik->jk', Z04); Tr2 = np.einsum('jiki->jk', Z04)
    lhsA = Tr1 + 2*Z1 + (2*np.trace(Z2)+4*z12)*E00; rhsA = 2*X.T@X + 4*np.outer(y,y) + (4*z@z + 8*z12)*E00
    dA = lhsA - rhsA; print(' (A) residual mod I:', np.abs(dA - np.trace(dA)/4*np.eye(4)).max())
    lhsB = Tr2 + 2*Z2 + (2*np.trace(Z1)+4*z12)*E00; rhsB = 2*X@X.T + 4*np.outer(z,z) + (4*y@y + 8*z12)*E00
    dB = lhsB - rhsB; print(' (B) residual mod I:', np.abs(dB - np.trace(dB)/4*np.eye(4)).max())
    print(' Tr1 Z0 =\n', Tr1); print(' 2X^TX=\n', 2*X.T@X); print(' Z1=\n',Z1); print(' yy^T', np.outer(y,y)); print(' x^Tx', x@x, 'y^Ty', y@y, 'z^Tz', z@z, 'z12', z12)
