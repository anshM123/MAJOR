import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
np.set_printoptions(precision=4, suppress=True, linewidth=150)
n=2; pts = np.load('../agentG3Q/n2_tight.npy')
def ttop(M):
    U,sv,Vh = np.linalg.svd(M); x = Vh[0].conj(); v = x@M@x; return x*np.exp(-1j*np.angle(v)/2), sv
for Psi in pts:
    T = to_magic(Psi,2); xs={}; svs={}
    for S in subsets(n):
        I = sector_idx(S,n); x, sv = ttop(T[np.ix_(I,I)]); full=np.zeros(16,complex); full[I]=x; xs[S]=full; svs[S]=sv
    print('||T||_1/||T|| =', svs[()].sum()/svs[()][0], ' sv P', svs[(0,)], ' sv Q', svs[(1,)])
    for S in subsets(n)[1:]:
        I = sector_idx(S,n); p = np.zeros(16,complex); p[I] = xs[()][I]
        print('  S',S,'|P_S x0|=%.4f'%np.linalg.norm(p),' |<x_S,P_S x0>|/|P_S x0|=%.4f'%(abs(np.vdot(xs[S],p))/np.linalg.norm(p)))
    I1 = sector_idx((0,),n); I12 = sector_idx((0,1),n)
    print('  x_12 inside x_1: |x_1[00]|=%.4f, x_2[00]=%.4f'%(abs(xs[(0,)][0]), abs(xs[(1,)][0])))
