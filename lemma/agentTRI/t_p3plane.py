"""Can the P3 direction be restricted to coordinate planes (n in span{e_a,e_b}) or to coordinate axes?"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(14)
def supP3_plane(P, a, b, starts=8):
    Pt = torch.tensor(P); Mt = MmatsT(Pt); best = -1
    def f(x):
        p = torch.tensor(x, requires_grad=True); z = torch.zeros(3, dtype=torch.complex128)
        z = z.index_put((torch.tensor([a]),), torch.complex(p[0:1], p[1:2])).index_put((torch.tensor([b]),), torch.complex(p[2:3], p[3:4]))
        v = -P3(Pt, Mt, z); v.backward(); return v.item(), np.nan_to_num(p.grad.numpy().copy())
    for t in range(starts):
        o = minimize(f, rng.standard_normal(4), jac=True, method='L-BFGS-B'); best = max(best, -o.fun)
    return best
if __name__ == '__main__':
  for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/plane_counter.npy', '../agentSTAR/npT_3_9_1e-2.npy', '../agentSTAR/npT_4_9_1e-2.npy']:
    P = normP(np.load(f)); Pt = torch.tensor(P); Mt = MmatsT(Pt)
    ax = max(P3(Pt, Mt, torch.eye(3, dtype=torch.complex128)[c]).item() for c in range(3))
    pl = max(supP3_plane(P, a, b) for a, b in PL); s, _ = supP3(P, rng)
    print(f'{os.path.basename(f):22s} sumC2 {lhs(P):.7f}  axes {ax:.7f}  planes {pl:.7f}  full {s:.7f}')
