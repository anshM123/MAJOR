"""Rotated forest bound: Theorem F in any orthonormal basis f gives V >= F2(f) = sum_k h(f_k) - min_k h(f_k).
Test whether sup_f F2(f) >= sum_c h(e_c) (would reduce (*) to a statement about h alone)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
def supF2(P, rng, starts=12):
    Mt = MmatsT(torch.tensor(P)); best = (-1, None)
    def f(x):
        p = torch.tensor(x, requires_grad=True); Q = orthT(torch.complex(p[:9], p[9:]).reshape(3, 3))
        hs = torch.stack([CnT(Mt, Q[:, k])**2 for k in range(3)])
        v = -(hs.sum() - hs.min()); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for t in range(starts):
        x0 = rng.standard_normal(18) if t else np.concatenate([np.eye(3).ravel(), np.zeros(9)])
        o = minimize(f, x0, jac=True, method='L-BFGS-B')
        if -o.fun > best[0]: best = (-o.fun, o.x)
    return best
if __name__ == '__main__':
    rng = np.random.default_rng(3)
    for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy']:
        P = normP(np.load(f)); s, _ = supF2(P, rng)
        print(f'{os.path.basename(f):22s} sumC2 {lhs(P):.6f}  supF2 {s:.6f}  diff {s-lhs(P):+.2e}', flush=True)
