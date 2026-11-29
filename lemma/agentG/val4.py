import numpy as np, sys, pickle, glob, time
import rep4
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize, SA_SB
R = rep4.Relax4(4, btypes=(), verbose=False)
bt = sys.argv[1].split(',')
blocks = []
for b in bt:
    for fn in sorted(glob.glob('blk4_n4_%s_p*.pkl' % b)):
        blocks += pickle.load(open(fn, 'rb'))
rng = np.random.default_rng(21)
for iso in [False, True]:
    z = rand_z(4, rng); z = isotropize(z) if iso else z / np.linalg.norm(z)
    t = time.time(); x = R.moments_from_z(z)
    SA, SB = SA_SB(z, 4)
    print('iso=%s moments %.0fs: norm-1 %.1e rel %.1e iso %.1e  objm-Qm %.1e objp-Qp %.1e  min eig %.2e' % (
        iso, time.time() - t, x[R.norm] - 1, np.abs(R.Rel @ x).max(), np.abs(x[R.zero]).max(),
        R.objm @ x - (SA - SB) / 2, R.objp @ x - (SA + SB) / 2,
        min(np.linalg.eigvalsh(R.gram(x, bl)).min() for bl in blocks)), flush=True)
    np.save('xtrue4_iso%d.npy' % iso, x)
