"""Deformed F1 at n=3 (d=2): u_k = |k>|00>, v_k = |k>(c|00> + s|11>), x = s^2.
Closed form: CGSL_tw excess = 1 - sqrt(1 - x + x^2) - (1-t)(2+t) x  (any component-diagonal budget gives the same B).
Positive for small x iff (1-t)(2+t) < 1/2  iff  t > (sqrt7-1)/2 = 0.8229."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, twb
from twb import ket
e = np.eye(2)
for t in [0.8, (np.sqrt(7) - 1) / 2, 0.83, 0.85]:
    out = []
    for x in [0.01, 0.05, 0.1, 0.2]:
        chi = np.sqrt(1 - x) * ket('00') + np.sqrt(x) * ket('11')
        U, V = twb.frame_np(np.kron(e[0], ket('00')), np.kron(e[1], ket('00')), np.kron(e[0], chi), np.kron(e[1], chi), 3, 2)
        ex = twb.excess(U, V, 3, t).item(); exs = twb.excess(U, V, 3, t, kind='DK').item()
        f = 1 - np.sqrt(1 - x + x * x) - (1 - t) * (2 + t) * x
        out.append(f'x={x}: {ex:+.6f} (formula {f:+.6f}, DK budget {exs:+.6f})')
    print(f't={t:.4f}: ' + ' | '.join(out))
