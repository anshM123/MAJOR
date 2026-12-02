"""continuation in t from a saved violating point. usage: cont.py m d mode stat seed.npy t_start t_end step"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from opt import *
m, d, mode, stat, seedf = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
t0, t1, st = float(sys.argv[6]), float(sys.argv[7]), float(sys.argv[8])
vs = np.load(seedf)
P = torch.tensor(np.stack([np.stack([v.real, v.imag]) for v in vs]))
t = t0; last = None
while t >= t1 - 1e-12:
    b = run(m, d, t, 4, mode, stat, seed=int(t*1e4), init=P)
    print(f"t={t:.4f} maxgap={b[0]:.4e}", flush=True)
    if b[0] > 1e-10:
        P = b[2]; last = (t, b[1])
    t -= st
if last: np.save(f"cont_{stat}_{mode}_m{m}_d{d}_t{last[0]:.4f}.npy", np.array(last[1]))
