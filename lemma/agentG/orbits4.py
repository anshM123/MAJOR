"""Agent G: orbits of n-tuples of 8-slot matchings under S_n x (S4 x S4 x conj)  (four replicas)."""
import numpy as np, itertools, time, sys
from math import comb
from site4 import NM, GT


def multisets(n):
    return np.array(list(itertools.combinations_with_replacement(range(NM), n)), dtype=np.int16)


def orbit_table(n, verbose=True):
    t0 = time.time()
    M = multisets(n)
    w = (NM ** np.arange(n)[::-1]).astype(np.int64)
    codes = M.astype(np.int64) @ w           # increasing (lexicographic)
    best = codes.copy()
    G16 = GT.astype(np.int16)
    for g in range(GT.shape[0]):
        U = np.sort(G16[g][M], axis=1).astype(np.int64)
        np.minimum(best, U @ w, out=best)
    uniq, inv = np.unique(best, return_inverse=True)
    if verbose:
        print('n=%d: %d multisets -> %d orbits (%.1fs)' % (n, len(M), len(uniq), time.time() - t0), flush=True)
    return M, codes, uniq, inv.astype(np.int32)


class Orb:
    def __init__(self, n, verbose=True):
        self.n = n
        self.M, self.codes, self.uniq, self.inv = orbit_table(n, verbose)
        self.norb = len(self.uniq)
        self.w = (NM ** np.arange(n)[::-1]).astype(np.int64)

    def of(self, T):
        """orbit index of tuples T (N, n) or a single tuple."""
        T = np.atleast_2d(np.asarray(T))
        c = np.sort(T, axis=1).astype(np.int64) @ self.w
        pos = np.searchsorted(self.codes, c)
        return self.inv[pos]


if __name__ == '__main__':
    for n in map(int, sys.argv[1:]):
        Orb(n)
