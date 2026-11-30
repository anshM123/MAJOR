"""T3: separability of the remainder form k_chi for S = Alt^2 / Sym^2 (U(3)-invariant, two eigenvalues):
compare the weight of k on its top eigenspace with the range of that weight over product vectors."""
import numpy as np
from scipy.optimize import minimize
exec(open('t2_sym.py').read().split("for name, Bs, Bp in")[0])
for name, Bs, Bp in [('Sym', Bsym, Balt), ('Alt', Balt, Bsym)]:
    K = reduced_form(Bs, Bp); K = (K + K.conj().T) / 2
    ko, ki = Bs.shape[1], Bp.shape[1]
    w, V = np.linalg.eigh(K)
    top = V[:, w > 0.5]; Pt = top @ top.conj().T
    pk = np.trace(K @ Pt).real / np.trace(K).real
    def frac(x, sgn):
        a = x[:2*ko].view(complex); b = x[2*ko:].view(complex)
        v = np.kron(a, b.conj()); v = v / np.linalg.norm(v)
        return sgn * np.vdot(v, Pt @ v).real
    vals = []
    for sgn in [1, -1]:
        best = np.inf
        for s in range(20):
            x0 = rng.standard_normal(2 * (ko + ki))
            best = min(best, minimize(frac, x0, args=(sgn,)).fun)
        vals.append(sgn * best)
    print('%s: k eigenvalues %s (top mult %d); weight of k on top space %.4f; product range [%.4f, %.4f] -> separable: %s'
          % (name, np.unique(np.round(w, 6)), top.shape[1], pk, vals[0], vals[1], vals[0] - 1e-9 <= pk <= vals[1] + 1e-9))
