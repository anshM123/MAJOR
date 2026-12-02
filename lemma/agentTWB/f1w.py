"""Exact family F1-W_m: u_k = |k> (x) W_m, v_k = |k> (x) |0^m>  (n = m+1 qubits).
Closed form (derived in RESULTS): F(t) = -2t,  B_tw = sqrt(1/2 + 1/(2m)),  excess = 1 - t - B... see below.
CGSL_tw excess = -F/2 - B = t - sqrt(1/2+1/(2m)).  Direct check with twb for n <= 10."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, twb
from fams import wst, zeros, core1
for m in [2, 3, 4, 5, 6, 7, 8, 9]:
    n = m + 1
    U, V = twb.frame_np(*core1(wst(m), zeros(m)), n, 2)
    for t in [2 / 3, 0.75]:
        lhs, B = twb.quantities(U, V, n, t, 'CGSL', 'tw')
        ex = (-lhs / 2 - B).item()
        print(f'n={n} t={t:.4f}: F={lhs.item():+.6f} (formula {-2*t:+.6f})  B_tw={B.item():.6f} (formula {np.sqrt(.5+.5/m):.6f})  '
              f'excess={ex:+.6f} (formula {t-np.sqrt(.5+.5/m):+.6f})', flush=True)
