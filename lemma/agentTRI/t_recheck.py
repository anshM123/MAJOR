import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(21)
for f in sys.argv[1:]:
    A = np.load(f); P = A if A.ndim == 3 else psi_of_sigma(A); P = normP(P); r = P.shape[2]
    cs = [Croof(P, rng, K=K, starts=6)[0] for K in (r, 2*r, 3*r+2)]
    s, _ = supP3(P, rng, starts=40); v, _ = Vlow(P, rng, starts=6); L = lhs(P)
    print(f'{os.path.basename(f)} sumC2 {L:.8f} Croof^2(K=r,2r,3r+2) {[round(c*c,8) for c in cs]} supP3 {s:.8f} V {v:.8f} T {Tval(P):.8f}', flush=True)
