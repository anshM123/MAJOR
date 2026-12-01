import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentTUBE'))
import numpy as np, time
from tube_ent import *
import tube_core as tc
from check_fam import dense
rng = np.random.default_rng(3)
for m in (1, 2, 3):
    x = 0.4 * rng.standard_normal(NPAR)
    C = build_C(x); Cd = dense(C, m)
    Rm1, nn = RF(C, m)
    print(m, Rm1, tc.R(Cd, m + 1) / tc.mu(m + 1) - 1, np.linalg.matrix_rank(Cd, 1e-9))
x = 0.2 * rng.standard_normal(NPAR); t = time.time(); C = build_C(x); RF(C, 50); print('time', time.time() - t)
