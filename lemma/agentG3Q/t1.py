import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from adv import *
import time
tests = {
 'G3': {S:1.0 for S in lib.SUBS},
 'A01 (site2 ancilla)': {(): 1.0, (0,): 1.0, (1,): 1.0, (0,1): 1.0},
 'pair(e,012)': {(): 1.0, (0,1,2): 1.0},
}
for nm, w in tests.items():
    t=time.time(); v, x = run(w, starts=6, seed=1)
    print(nm, 'min', v, f'{time.time()-t:.1f}s', flush=True)
