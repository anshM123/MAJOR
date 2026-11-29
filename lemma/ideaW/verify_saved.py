"""Re-verify saved k=2 counterexamples with the loop-based implementation in verify_k2.py."""
import numpy as np, sys, glob
import importlib.util
src = open('verify_k2.py').read().split('rng=np.random')[0]
ns = {}; exec(src, ns)
from core import D_val
for fn in sys.argv[1:]:
    z = np.load(fn); F, A = z['F'], z['A']; k = F.shape[0]
    if k != 9: print(fn, 'skip (k!=2)'); continue
    d2, r0, rs = ns['D2'](F, A); d1, _, _, eigs = D_val(F, A, 2, return_all=True)
    nu3 = min(min(a[0], b[0]) for a, b in eigs)
    print(fn, 'D(core)=%.10g D(loops)=%.10g r=%.6g r_i=%s nu3min=%.5g' % (d1, d2, r0, np.round(rs, 6), nu3))
