"""Do numerically found zeros enlarge the zero-forced kernel?  Also describe them (single-site isotropy, Schmidt
spectra)."""
import numpy as np, pickle, sys, glob, itertools
from exact4 import Exact
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import reduced
X = Exact(4)
known = pickle.load(open('exact4_zeros.pkl', 'rb'))['xs']
found = []
for fn in glob.glob('zero_search4_*.pkl'):
    found += pickle.load(open(fn, 'rb'))
print('%d numerical zeros' % len(found))
for q, z in found[:6]:
    # single-site sigma_s = Tr_rest z z^T : isotropic site iff ... ; and Schmidt ranks
    desc = []
    for s in range(4):
        T = np.moveaxis(z.reshape([3] * 4), s, 0).reshape(3, 27)
        sig = T @ T.T
        desc.append('%.1e' % np.abs(sig).max())
    sv = [np.linalg.svd(np.moveaxis(z.reshape([3]*4), list(K) + [t for t in range(4) if t not in K], range(4)).reshape(3**len(K), -1), compute_uv=False) for K in [(0,), (1,), (0, 1), (0, 2), (0, 3)]]
    print('  Q=%.1e  |sigma_s| per site %s  Schmidt ranks (1|234,2|134,12|34,13|24,14|23) %s' % (
        q, desc, [int((v > 1e-5).sum()) for v in sv]))
xk = [x / x[X.R.norm_orb] for name, x in known]
xf = [X.R.moments_from_z(z) for q, z in found if q < 1e-9]
print('block: size, rank(known zeros), rank(known + found), rank(found alone)')
for k, (lam, tuples, B, G) in enumerate(X.blocks):
    def rk(xl):
        if not xl: return 0
        S = sum(G @ x for x in xl); S = 0.5 * (S + S.T)
        return int((np.linalg.eigvalsh(S) > 1e-7).sum())
    a, b, c = rk(xk), rk(xk + xf), rk(xf)
    print('  %s %3d   %3d  %3d  %3d %s' % (lam, G.shape[0], a, b, c, '  <-- new' if b > a else ''))
