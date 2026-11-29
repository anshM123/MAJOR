# Structure of the rank-2 minimisers: rank, operator-Schmidt spectra across each copy|rest cut,
# and single-copy marginal spectra (Pi_2 (x) |e><e| gives marginals with spectrum (1,1,0)-type on one copy, (2,0,0) on others).
import sys, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/ideaQ')
from qlib import *
np.set_printoptions(precision=4, suppress=True)

def invariants(C, d, k):
    N = d ** k
    T = C.reshape((d,) * (2 * k))
    sv = np.linalg.svd(C, compute_uv=False)
    rep = {'singvals_C': np.round(sv[:6], 5)}
    for i in range(k):
        # operator Schmidt decomposition across copy i | rest
        rows = [i, k + i]
        rest = [s for s in range(k) if s != i] + [k + s for s in range(k) if s != i]
        X = np.transpose(T, rows + rest).reshape(d * d, -1)
        s = np.linalg.svd(X, compute_uv=False)
        rep[f'OSchmidt_copy{i}|rest'] = np.round(s[:6] / s[0], 5)
        # single-copy marginal Tr_rest C (d x d operator) spectrum
        rho = np.einsum(T.shape and 'ab' + ''.join('') or '', C) if False else None
        Cm = Model(d, k, dense=False)._ptrace(C, [s for s in range(k) if s != i])
        ev = np.linalg.eigvalsh((Cm + Cm.conj().T) / 2)
        rep[f'marginal_copy{i}_eig'] = np.round(np.sort(ev)[::-1] / max(abs(ev).max(), 1e-300), 4)
    return rep

cases = [([0.3, 0.4], 2), ([0.5, 0.2], 2), ([0.1, 0.5], 2), ([0.5, 0.5], 2), ([0.45, 0.45, 0.3], 3), ([0.2, 0.35, 0.5], 3), ([0.1, 0.2, 0.45], 3)]
rng = np.random.default_rng(42)
for t, k in cases:
    m = Model(3, k)
    v, C = min_ratio(m, t, r=2, restarts=25, rng=rng, return_C=True)
    W = witness_W(t)
    print(f"\nk={k} t={t}: min ratio {v:+.8f}  witness W {W:+.8f}  copy with largest t: {int(np.argmax(t))}")
    rep = invariants(C / np.linalg.norm(C), 3, k)
    for kk, vv in rep.items():
        print(f"   {kk}: {vv}")
