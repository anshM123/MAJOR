import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
from t_p3plane import supP3_plane
rng = np.random.default_rng(41)
for f in sys.argv[1:]:
    P = normP(np.load(f)); r = P.shape[2]; L = lhs(P); T = Tval(P)
    s, _ = supP3(P, rng, starts=40); pl = max(supP3_plane(P, a, b, starts=12) for a, b in PL)
    v = max(Vlow(P, rng, K=K, starts=6)[0] for K in (3, 9)); c = min(Croof(P, rng, K=K, starts=8)[0] for K in (r, r+1))
    print(f'{os.path.basename(f)}: sumC2 {L:.8f} supP3_plane {pl:.8f} supP3 {s:.8f} Croof^2 {c*c:.8f} V {v:.8f} T {T:.6f}', flush=True)
    print(f'   (plane-sumC2)/T {(pl-L)/T:+.2e}  (supP3-sumC2)/T {(s-L)/T:+.2e}  (V-Croof^2)/T {(v-c*c)/T:+.2e}  (V-sumC2)/T {(v-L)/T:+.2e}')
