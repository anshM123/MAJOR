"""Random-direction perturbations of the tight families (onesite, Wcore, Wcore-1site, F1-W at its own threshold) :
max excess over 300 random directions at eps = 1e-3, 1e-2, 5e-2.  usage: tightpert.py n t"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, twb
from fams import families
n, t = int(sys.argv[1]), float(eval(sys.argv[2])); rng = np.random.default_rng(3)
F = families(n)
for nm in ['onesite', 'Wcore', 'Wcore-1site', 'F1-W', 'F4-Bell', 'GHZ']:
    f = np.stack([np.asarray(v, dtype=complex) for v in F[nm]])
    U, V = twb.frame_np(*f, n, 2); ex0 = twb.excess(U, V, n, t).item()
    out = []
    for eps in [1e-3, 1e-2, 5e-2]:
        mx = -9
        for _ in range(150):
            dz = rng.standard_normal(f.shape) + 1j * rng.standard_normal(f.shape)
            U, V = twb.frame_np(*(f + eps * dz), n, 2); mx = max(mx, twb.excess(U, V, n, t).item())
        out.append(f'eps={eps:g}: {mx:+.2e}')
    print(f'n={n} t={t:.3f} {nm:12s} excess0={ex0:+.2e}  max perturbed: ' + '  '.join(out), flush=True)
