import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(31)
for f in sys.argv[1:]:
    A = np.load(f); P = A if A.ndim == 3 else psi_of_sigma(A); P = normP(P); r = P.shape[2]
    c = min(Croof(P, rng, K=K, starts=10)[0] for K in (r, r+1))
    v = max(Vlow(P, rng, K=K, starts=6)[0] for K in (3, 9))
    s, _ = supP3(P, rng, starts=30); L = lhs(P); T = Tval(P)
    print(f'{os.path.basename(f)}: sumC2 {L:.8f} Croof^2 {c*c:.8f} supP3 {s:.8f} V {v:.8f} | (V-Croof^2)/T {(v-c*c)/T:+.2e} (supP3-sumC2)/T {(s-L)/T:+.2e} (supP3-Croof^2)/T {(s-c*c)/T:+.2e}', flush=True)
