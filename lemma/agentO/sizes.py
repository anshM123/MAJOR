"""Exact size estimates for replica (moment) relaxations of EP_4(3).

V = (C^3)^{(x)4} (x) Q, Q = C^2.  A moment operator X_f on V^{(x)r} (r replicas, letter string f with p a's and q b's)
commutes with g^{(x)r}, g in U(3)^4 x U(2), so X_f lies in (x)_l A_l, A_l = image of C[S_r] on (C^{n_l})^{(x)r}
= (+)_{lam |- r, len<=n_l} M_{f^lam}.  X_f is also left/right invariant under G_f = S_p x S_q acting diagonally
on all five factors, so its block for (lam^1..lam^4, mu) has size
      m(lam) = dim [ (x)_l S^{lam^l} ]^{S_p x S_q}  = (1/|G|) sum_{h in G} prod_l chi^{lam^l}(h).
Real coordinates (Hermitian blocks, real after the conjugation average): sum_lam m(m+1)/2, then divided (roughly)
by the S_4 site symmetry (we count exactly with orbits of the 4-tuple (lam^1..lam^4), which is an upper bound on
the reduction because site permutations also act inside a block when lam^l repeat).
"""
import itertools, math, sys
from functools import lru_cache
from collections import Counter

def partitions(n, maxlen):
    def rec(n, mx):
        if n == 0:
            yield ()
            return
        for k in range(min(n, mx), 0, -1):
            for rest in rec(n - k, k):
                yield (k,) + rest
    return [p for p in rec(n, n) if len(p) <= maxlen]

@lru_cache(None)
def mn_char(lam, mu):
    """Murnaghan-Nakayama: chi^lam(cycle type mu)."""
    lam = tuple(x for x in lam if x > 0)
    if sum(lam) == 0:
        return 1
    if not mu:
        return 1 if sum(lam) == 0 else 0
    k = mu[0]
    rest = mu[1:]
    # remove border strips of size k; use beta-set representation
    L = len(lam)
    beta = [lam[i] + (L - 1 - i) for i in range(L)]
    total = 0
    bset = set(beta)
    for b in beta:
        if b - k >= 0 and (b - k) not in bset:
            nb = sorted([x for x in beta if x != b] + [b - k], reverse=True)
            # sign = (-1)^{number of beta between b-k and b}
            ht = sum(1 for x in beta if b - k < x < b)
            newlam = tuple(nb[i] - (L - 1 - i) for i in range(L))
            total += (-1) ** ht * mn_char(newlam, rest)
    return total

def cycle_type(perm):
    n = len(perm); seen = [False]*n; ct = []
    for i in range(n):
        if not seen[i]:
            j = i; c = 0
            while not seen[j]:
                seen[j] = True; j = perm[j]; c += 1
            ct.append(c)
    return tuple(sorted(ct, reverse=True))

def young_subgroup_classes(p, q):
    """Counter of cycle types of S_p x S_q elements (as elements of S_{p+q})."""
    cnt = Counter()
    for s in itertools.permutations(range(p)):
        for t in itertools.permutations(range(q)):
            perm = list(s) + [p + x for x in t]
            cnt[cycle_type(perm)] += 1
    return cnt

def block_sizes(r, p, ns=(3, 3, 3, 3, 2), group=None):
    """Return dict lam-tuple -> m(lam) for the family with p a's, r-p b's."""
    cls = group if group is not None else young_subgroup_classes(p, r - p)
    order = sum(cls.values())
    parts = [partitions(r, n) for n in ns]
    out = {}
    for lam in itertools.product(*parts):
        s = 0
        for ct, c in cls.items():
            pr = c
            for l in lam:
                pr *= mn_char(l, ct)
            s += pr
        assert s % order == 0
        m = s // order
        if m:
            out[lam] = m
    return out

def summarize(r, p, label=None, ns=(3, 3, 3, 3, 2), group=None):
    bs = block_sizes(r, p, ns, group)
    nblk = len(bs)
    coords = sum(m * (m + 1) // 2 for m in bs.values())
    # site-orbit reduction of block list (lam^1..lam^4 up to permutation)
    orb = {}
    for lam, m in bs.items():
        key = (tuple(sorted(lam[:4])), lam[4])
        orb[key] = m
    coords_site = sum(m * (m + 1) // 2 for m in orb.values())
    mx = max(bs.values())
    sq = sum(m * m for m in orb.values())
    print(f"{label or (r,p)}: r={r} p={p} blocks={nblk} (site-orbits {len(orb)}), max block {mx}, "
          f"sum m(m+1)/2 = {coords:.4g} (site-reduced <= {coords_site:.4g}), sum m^2 (site) = {sq:.4g}")
    return bs, orb

if __name__ == "__main__":
    # sanity: dims
    for n in range(2, 7):
        assert sum(mn_char(l, (1,) * n) ** 2 for l in partitions(n, n)) == math.factorial(n)
    print("S_r algebra dims on C^3 / C^2:")
    for r in range(2, 7):
        d3 = sum(mn_char(l, (1,) * r) ** 2 for l in partitions(r, 3))
        d2 = sum(mn_char(l, (1,) * r) ** 2 for l in partitions(r, 2))
        print(f"  r={r}: dim A(C^3)={d3}, dim A(C^2)={d2}, full commutant dim = {d3**4*d2:.4g}")
    print("\nFour replicas (Tomar):")
    for p in (4, 3, 2):
        summarize(4, p, f"X{p}{4-p}")
    print("\nFive replicas, one-sided a b^4 and others:")
    for p in (1, 2):
        summarize(5, p, f"X{p}{5-p}")
    print("\nSix replicas:")
    for p in (3, 2, 1, 4, 5, 6):
        summarize(6, p, f"X{p}{6-p}")
