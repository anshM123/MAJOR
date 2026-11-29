import pickle, glob, numpy as np, sys
fn, bts = sys.argv[1], sys.argv[2].split(',')
D = pickle.load(open(fn, 'rb')); Xs = D['Xs']
labels = []
for b in bts:
    for f in sorted(glob.glob('blk4_n4_%s_p*.pkl' % b)):
        L = pickle.load(open(f, 'rb'))
        labels += [(x[0], x[1], x[2], x[3]) for x in L]
        del L
assert len(labels) == len(Xs), (len(labels), len(Xs))
tot = sum(np.trace(X) for X in Xs)
rows = []
for (b, lam, sh, r), X in zip(labels, Xs):
    w = np.linalg.eigvalsh(X)
    rk = int(np.sum(w > 1e-6 * max(w.max(), 1e-30)))
    rows.append((np.trace(X), b, lam, sh, r, rk, w.max()))
rows.sort(reverse=True)
print('total trace %.4f, blocks %d' % (tot, len(rows)))
for t, b, lam, sh, r, rk, wm in rows[:25]:
    print('%s %s %-22s size %3d  rank %3d  trace %.3e' % (b, lam, sh, r, rk, t))
nz = [x for x in rows if x[0] > 1e-6 * tot]
print('blocks carrying > 1e-6 of trace: %d of %d; j-content of top:' % (len(nz), len(rows)))
from collections import Counter
print(Counter(j for x in nz for j in x[2]))
