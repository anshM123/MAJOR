"""Solve the four-replica relaxation with the dense barrier solver.
usage: python3 solve4b.py n obj(Qm|Qp) iso(0|1) btypes(comma) [pkl files...]"""
import sys, time, pickle, glob, numpy as np
import rep4
from barrier import LMI
n, which, iso = int(sys.argv[1]), sys.argv[2], bool(int(sys.argv[3]))
bt = sys.argv[4].split(',')
if n <= 3:
    R = rep4.Relax4(n, btypes=tuple(bt), verbose=False)
    blocks = R.blocks
else:
    R = rep4.Relax4(n, btypes=(), verbose=True)
    blocks = []
    for b in bt:
        for fn in sorted(glob.glob('blk4_n%d_%s_p*.pkl' % (n, b))):
            blocks += pickle.load(open(fn, 'rb'))
keep = sys.argv[5] if len(sys.argv) > 5 else 'all'
if keep == 'noj0':
    blocks = [bl for bl in blocks if 0 not in bl[1]]
print('blocks: %d, max %d, svec %d' % (len(blocks), max(b[3] for b in blocks), sum(b[3]*(b[3]+1)//2 for b in blocks)), flush=True)
nx = R.norb
E = [np.eye(nx)[[R.norm]], R.Rel]; e = [np.ones(1), np.zeros(R.Rel.shape[0])]
if iso:
    zi = np.where(R.zero)[0]; Z = np.zeros((len(zi), nx)); Z[np.arange(len(zi)), zi] = 1
    E.append(Z); e.append(np.zeros(len(zi)))
E = np.vstack(E); e = np.concatenate(e)
c = R.objm if which == 'Qm' else R.objp
bl = [(b[3], b[4]) for b in blocks]; del blocks
P = LMI(bl, E, e, c)
val, lb, y = P.solve(mu_min=float(sys.argv[6]) if len(sys.argv) > 6 else 1e-8)
print('RESULT n=%d 4-replica %s iso=%s blocks=%s keep=%s: value %.8e  certified-gap lower bound %.3e' % (
    n, which, iso, ','.join(bt), keep, val, lb), flush=True)
np.save('x4_n%d_%s_iso%d_%s.npy' % (n, which, iso, '_'.join(bt)), P.x0 + P.N @ y)
