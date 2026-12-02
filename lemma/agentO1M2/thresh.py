"""bisection for the threshold t* of an (O1)-type statement in a mode. usage: thresh.py m d mode stat lo hi nst"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from opt import *
m, d, mode, stat = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], sys.argv[4]
lo, hi, nst = float(sys.argv[5]), float(sys.argv[6]), int(sys.argv[7])
init = None
for it in range(14):
    mid = (lo+hi)/2
    b = run(m, d, mid, nst, mode, stat, seed=it, init=init)
    if b[0] > 1e-9:
        hi = mid; init = b[2]; bestv = b[1]
    else:
        lo = mid
    print(f"t={mid:.6f} maxgap={b[0]:.3e}", flush=True)
print(f"THRESHOLD m={m} d={d} mode={mode} stat={stat}: t* in [{lo:.6f},{hi:.6f}]")
np.save(f"thr_{stat}_{mode}_m{m}_d{d}.npy", np.array(bestv))
