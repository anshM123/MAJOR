import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
np.set_printoptions(precision=4, suppress=True, linewidth=150)
n=2; pts = np.load('../agentG3Q/n2_tight.npy')
def takagi_top(M):
    U,sv,Vh = np.linalg.svd(M); x = Vh[0].conj(); v = x@M@x; return x*np.exp(-1j*np.angle(v)/2), sv
for Psi in pts:
    T = to_magic(Psi,2); T4 = T.reshape(4,4,4,4)
    P = T4[0,:,0,:]; Q = T4[:,0,:,0]; c = T[0,0]
    print('c',np.round(c,4),' TrP/4',np.round(np.trace(P)/4,4),' TrQ/4',np.round(np.trace(Q)/4,4))
    K = np.kron(np.eye(4),P)+np.kron(Q,np.eye(4))-c*np.eye(16); Om = T-K
    # check Om antisym blocks: Om[(i,j),(i',j')] antisym in i,i' and j,j'
    O4 = Om.reshape(4,4,4,4)
    print(' Om sym-part err', np.abs(O4+O4.transpose(2,1,0,3)).max(), np.abs(O4+O4.transpose(0,3,2,1)).max(), '|Om|',np.linalg.norm(Om))
    x0,sv0 = takagi_top(T); xP,svP = takagi_top(P); xQ,svQ = takagi_top(Q)
    print(' sv T', sv0); print(' sv P', svP, ' sv Q', svQ, ' |c|', abs(c))
    X = x0.reshape(4,4); print(' sv of X (site cut)', np.linalg.svd(X,compute_uv=False))
    print(' X =\n', np.round(X,3)); print(' xP', np.round(xP,3), ' xQ', np.round(xQ,3))
