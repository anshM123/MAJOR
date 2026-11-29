"""Streaming version of solve4b (n = 4): blocks are converted pickle by pickle to keep memory low.
usage: python3 solve4s.py obj(Qm|Qp) iso(0|1) btypes [filter]"""
import sys, time, pickle, glob, numpy as np
import rep4
from barrier import LMI, pdsolve
which, iso, bt = sys.argv[1], bool(int(sys.argv[2])), sys.argv[3].split(',')
filt = sys.argv[4] if len(sys.argv) > 4 else 'all'
R = rep4.Relax4(4, btypes=(), verbose=False)
nx = R.norb
E = [np.eye(nx)[[R.norm]], R.Rel]; e = [np.ones(1), np.zeros(R.Rel.shape[0])]
if iso:
    zi = np.where(R.zero)[0]; Z = np.zeros((len(zi), nx)); Z[np.arange(len(zi)), zi] = 1
    E.append(Z); e.append(np.zeros(len(zi)))
E = np.vstack(E); e = np.concatenate(e)
x0N = LMI.nullspace(E, e)
def keep(bl):
    if filt == 'all':
        return True
    if filt == 'no0':
        return 0 not in bl[1]
    if filt == 'no4':
        return 4 not in bl[1]
    if filt.startswith('o12x'):      # only {1,2}, and drop lambdas with given #(j=1) counts, e.g. o12x04
        return set(bl[1]) <= {1, 2} and str(bl[1].count(1)) not in filt[4:]
    if filt == 'o12sym':             # only {1,2}, only Stab-trivial (fully symmetric) GT components
        return set(bl[1]) <= {1, 2} and all(len(sh) == 1 for sh in bl[2])
    if filt == 'o12nosym':
        return set(bl[1]) <= {1, 2} and not all(len(sh) == 1 for sh in bl[2])
    if filt.startswith('drop'):
        return not (set(int(c) for c in filt[4:]) & set(bl[1]))
    if filt.startswith('only'):
        return set(bl[1]) <= set(int(c) for c in filt[4:])
    return True
def gen():
    for b in bt:
        for fn in sorted(glob.glob('blk4_n4_%s_p*.pkl' % b)):
            L = pickle.load(open(fn, 'rb'))
            while L:
                bl = L.pop(0)
                if keep(bl):
                    yield (bl[3], bl[4])
c = R.objm if which == 'Qm' else R.objp
P = LMI(gen(), E, e, c, x0N=x0N)
pobj, dobj, y = pdsolve(P, tol=1e-8)
print('RESULT n=4 4-replica %s iso=%s blocks=%s filter=%s: primal %.8e  dual %.8e' % (
    which, iso, ','.join(bt), filt, pobj, dobj), flush=True)
import pickle
pickle.dump(dict(y=y, Xs=P.Xs), open('pd4_%s_iso%d_%s_%s.pkl' % (which, int(iso), '_'.join(bt), filt), 'wb'))
np.save('x4s_%s_iso%d_%s_%s.npy' % (which, iso, '_'.join(bt), filt), P.x0 + P.N @ y)
