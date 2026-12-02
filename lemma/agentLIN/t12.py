import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lin import *
pts = np.load('../agentG3Q/n2_tight.npy'); n=2
g = np.ones((4,4)); g[0,0]=3; G = np.kron(g,g)
for Psi in pts:
    T = to_magic(Psi,n); tot, det = Fm(T,n,True)
    Np = np.linalg.svd(T*G, compute_uv=False).sum()
    rhs = sum(2**len(S)*2*np.linalg.norm(T[np.ix_(sector_idx(S,n),sector_idx(S,n))],2) for S in subsets(n))
    print('F=%.2e  N_common - 2sum||T_S|| = %.4f'%(tot, Np-rhs))
