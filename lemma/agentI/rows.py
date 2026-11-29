"""Agent I: identity rows of the four-replica zzzb Gram, in MY isotypic bases (replica-trivial components),
for chosen sorted lambdas; G's coset-sum builder (fastblocks4) is reused by monkeypatching its basis hooks.

usage: python3 rows.py n lam1,lam2,...        e.g.  python3 rows.py 4 2222,2221,2211,2111,1111
output: rows_n{n}_{lam}.pkl  (list of (label, m, rows (m(m+1)/2, norb)))"""
import sys, os, time, pickle, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/MAJOR/lemma/agentG')
import numpy as np
import sym
import rep4, fastblocks4 as F

HERE = os.path.dirname(os.path.abspath(__file__))

def build(n, lams, verbose=True):
    R = rep4.Relax4(n, btypes=(), verbose=False)
    bases = {lam: sym.IsoBasis(lam, sym.groups_of(lam)) for lam in lams}
    orig = itertools.combinations_with_replacement
    class _It:
        @staticmethod
        def combinations_with_replacement(a, k):
            return [l for l in orig(a, k) if l in bases]
    F.itertools = type('m', (), {'combinations_with_replacement': staticmethod(_It.combinations_with_replacement),
                                  'permutations': itertools.permutations, 'product': itertools.product})
    F.rep_sym_basis = lambda b, lam: np.ones((1, 1))
    F.gt_blocks = lambda V, ms, lam: [(k['label'], k['U'][:, 0, :]) for k in bases[lam].kappas if k['triv']]
    bl = F.build_blocks_fast(R, 'zzzb', verbose=verbose)
    out = {}
    for (b, lam, label, r, rows) in bl:
        out.setdefault(lam, []).append((label, r, rows))
    return R, bases, out

if __name__ == '__main__':
    n = int(sys.argv[1])
    lams = [tuple(int(c) for c in s) for s in sys.argv[2].split(',')]
    t0 = time.time()
    R, bases, out = build(n, lams)
    for lam, L in out.items():
        pickle.dump(L, open(os.path.join(HERE, 'rows_n%d_%s.pkl' % (n, ''.join(map(str, lam)))), 'wb'), protocol=4)
    print('done %.0fs' % (time.time() - t0), flush=True)
