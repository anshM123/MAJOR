"""upper bounds on s_up*(n), s_two*(n) from the SS-block Ritz values (SS-Ritz top <= lambda_max, SS-Ritz min >= lambda_min)."""
import numpy as np, sys, time
from scipy.optimize import brentq
from ss_fast import tensors4, ss_pencil4, ritz4
def coeffs(name, n):
    c = np.zeros(n + 1)
    if name == 'W': c[1] = 1
    elif name == 'D2': c[2] = 1
    elif name == 'D3': c[3] = 1
    elif name == 'Dhalf': c[n // 2] = 1
    elif name == 'GHZ2': c[0] = c[n] = 1
    return c
def vals(name, n, s):
    MS, RS, F = ss_pencil4(n, coeffs(name, n), tensors4(n, s)); ev, evd = ritz4(MS, RS, F); return ev.min(), evd.max()
def thr(name, n, which, lo=0.01, hi=None):
    if hi is None: hi = min(0.4999, float(np.tanh(np.log(10)*11/(2*n))))  # keep n*log10((1+s)/(1-s)) <= 11
    f = (lambda s: vals(name, n, s)[1] - 1) if which == 'up' else (lambda s: -(vals(name, n, s)[0] + 1))
    if f(hi) < 0: return -hi    # negative = 'no crossing below |value|'
    return brentq(f, lo, hi, xtol=1e-4)
for n in [int(x) for x in sys.argv[1].split(',')]:
    for name in sys.argv[2].split(','):
        t = time.time(); lo, hi = vals(name, n, 0.4)
        print(f"n={n:3d} {name:5s}: SS-Ritz at 2/5 [{lo:.4f}, top {hi:.4f}]  s_up* <= {thr(name, n, 'up'):.4f}  s_two* <= {thr(name, n, 'two'):.4f} [{time.time()-t:.0f}s]", flush=True)
