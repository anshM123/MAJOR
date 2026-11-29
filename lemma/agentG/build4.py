"""Build four-replica PSD block rows at n (fast coset-sum builder), one part of the lambda list.
usage: python3 build4.py n btype part nparts      -> blk4_n{n}_{btype}_p{part}.pkl"""
import sys, time, pickle, itertools, os
import numpy as np
import rep4, fastblocks4 as F
n, b, part, nparts = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
R = rep4.Relax4(n, btypes=(), verbose=True)
orig = itertools.combinations_with_replacement
lams = list(orig(rep4.JO, n))
mine = set(lams[part::nparts])
# monkeypatch the lambda enumeration used by the builder
class _It:
    @staticmethod
    def combinations_with_replacement(a, k):
        return [l for l in orig(a, k) if l in mine]
F.itertools = type('m', (), {'combinations_with_replacement': staticmethod(_It.combinations_with_replacement),
                              'permutations': itertools.permutations, 'product': itertools.product})
t0 = time.time()
bl = F.build_blocks_fast(R, b, verbose=True)
pickle.dump(bl, open('blk4_n%d_%s_p%d.pkl' % (n, b, part), 'wb'), protocol=4)
print('done %s part %d: %d blocks in %.0fs' % (b, part, len(bl), time.time() - t0), flush=True)
