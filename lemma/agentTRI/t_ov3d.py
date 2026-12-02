"""(OV_d): Croof(sigma)^2 <= V(sigma) for sigma on C^2 x C^d (d=3,4), random + low-rank states."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
def _v_fd(x, Pt, K, d):
    p = torch.tensor(x, requires_grad=True)
    Q = orthT(torch.complex(p[:d*K], p[d*K:]).reshape(K, d)); v = -VKT(Pt, Q); v.backward()
    return v.item(), np.nan_to_num(p.grad.numpy().copy())
def Vlowd(P, rng, d, K=None, starts=4):
    K = K or d*d; Pt = torch.tensor(P); best = np.inf
    for s in range(starts):
        o = minimize(_v_fd, rng.standard_normal(2*d*K), args=(Pt, K, d), jac=True, method='L-BFGS-B', options={'maxiter': 3000})
        best = min(best, o.fun)
    return -best
if __name__ == '__main__':
    rng = np.random.default_rng(11); d = int(sys.argv[1]); N = int(sys.argv[2])
    for t in range(N):
        r = int(rng.integers(2, 2*d)); P = rand_psi(r, rng, d)
        if t % 2: P[:, :, 1:] *= rng.uniform(0.05, 0.4)
        P = normP(P); c, _ = Croof(P, rng, starts=3); v = Vlowd(P, rng, d, starts=3)
        print(f'd={d} r={r} Croof^2 {c*c:.6f}  V {v:.6f}  T {Tval(P):.6f}  margin {v-c*c:+.2e}', flush=True)
