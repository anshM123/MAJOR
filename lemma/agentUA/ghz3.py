"""qutrit GHZ_n = sum_a |a^n> (full qutrit space, Lanczos): spectrum at s and thresholds."""
import numpy as np, sys, time
from scipy.optimize import brentq
from core import Anchor, ghz
def vals(n, s):
    sp = Anchor(ghz(n), s).spectrum(k=1, tol=1e-8); return sp['SA'][0], sp['LA'][-1]
n = int(sys.argv[1]); mode = sys.argv[2]
if mode == 'thr':
    t = time.time()
    fu = lambda s: vals(n, s)[1] - 1; f2 = lambda s: -(vals(n, s)[0] + 1)
    su = brentq(fu, 0.3, 0.4999, xtol=1e-4) if fu(0.4999) > 0 else float('nan')
    s2 = brentq(f2, 0.3, 0.4999, xtol=1e-4) if f2(0.4999) > 0 else float('nan')
    lo, hi = vals(n, 0.4)
    print(f"GHZ3 n={n}: at 2/5 [{lo:.5f}, top {hi:.5f}]  s_up*={su:.4f}  s_two*={s2:.4f} [{time.time()-t:.0f}s]", flush=True)
else:
    for s in [float(x) for x in mode.split(',')]:
        t = time.time(); lo, hi = vals(n, s); print(f"GHZ3 n={n} s={s}: [{lo:.5f}, top {hi:.5f}] [{time.time()-t:.0f}s]", flush=True)
