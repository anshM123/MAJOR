import numpy as np, itertools, sys
from anchors import *
H = np.load(sys.argv[1]); its = [int(x) for x in sys.argv[2].split(',')]
combos = list(itertools.combinations_with_replacement(range(3), 3))
cols = []
for c in combos:
    v = sum(word(''.join(map(str, p))) for p in set(itertools.permutations(c))).real
    cols.append(v/np.linalg.norm(v))
basis = np.stack(cols, 1)
for i in its:
    th = H[i, 2:]; a = basis @ th; a = a/np.linalg.norm(a)
    np.save('cand_sym3_it%d.npy' % i, a)
    print(i, H[i, 0], 'coeffs on sym basis', np.round(th/np.linalg.norm(th), 4), [ ''.join(map(str,c)) for c in combos])
