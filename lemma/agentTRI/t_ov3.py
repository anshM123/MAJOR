"""Test (OV3): Croof(sigma)^2 <= V(sigma)  (implies (Q) and (*)).  Croof is an upper bound, V a lower bound,
so a positive margin V - Croof^2 is a valid (numerical) confirmation."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
import glob
rng = np.random.default_rng(1)
files = ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy']
out = []
for f in files:
    P = normP(np.load(f)); c, _ = Croof(P, rng, starts=6); v, _ = Vlow(P, rng, starts=6)
    print(f'{os.path.basename(f):22s} r={P.shape[2]} sumC2 {lhs(P):.6f}  Croof^2 {c*c:.6f}  V {v:.6f}  T {Tval(P):.6f}  margin {v-c*c:+.2e}', flush=True)
for t in range(int(sys.argv[1]) if len(sys.argv) > 1 else 30):
    r = int(rng.integers(3, 6)); P = rand_psi(r, rng)
    # bias toward near-pure / low-rank-ish states sometimes
    if t % 2: P[:, :, 1:] *= rng.uniform(0.05, 0.5)
    P = normP(P)
    c, _ = Croof(P, rng, starts=4); v, _ = Vlow(P, rng, starts=4)
    print(f'rand r={r} sumC2 {lhs(P):.6f}  Croof^2 {c*c:.6f}  V {v:.6f}  T {Tval(P):.6f}  margin {v-c*c:+.2e}', flush=True)
