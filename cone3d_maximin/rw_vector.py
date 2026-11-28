"""Rota-Weinberg-type vector v(U)=min(|U|,2,6-|U|) on 5 parties + purifier O.

Checks (exact integer arithmetic):
 1. v satisfies every instance of SA, AL and MMI on the 6-element ground set
    (i.e. v is in the 5-party MMI cone);
 2. which of the 372 five-party RT facets it violates, by orbit;
 3. for every facet, whether some purification rewriting (replace S(U) by
    S(U^c), U^c taken in ABCDEO, term by term) makes the negative family
    laminar (pairwise nested or disjoint) = 'directly maximin provable' (DMP)
    in the sense of Rota-Weinberg 1712.10004;
 4. structure of v: all 15 pairwise mutual informations vanish.
Run: python3 -I rw_vector.py
"""
import itertools, json, os, sys

HERE = os.path.dirname(os.path.abspath(__file__))
FAC = os.path.join(HERE, '..', 'strips', 'data', 'facets_n5_all372.json')
P = 'ABCDE'
ALL6 = frozenset('ABCDEO')

def v6(U):
    k = len(U)
    return min(k, 2, 6 - k)

def S(U):  # entropy of a subset of ABCDEO (pure total state)
    U = frozenset(U)
    if len(U) == 0 or len(U) == 6:
        return 0
    return v6(U)

def subsets(ground, nonempty=True):
    g = sorted(ground)
    for r in range(1 if nonempty else 0, len(g) + 1):
        for c in itertools.combinations(g, r):
            yield frozenset(c)

# 1. MMI cone membership
worst = {}
for X in subsets(ALL6):
    for Y in subsets(ALL6 - X):
        sa = S(X) + S(Y) - S(X | Y)
        al = S(X | Y) - abs(S(X) - S(Y))
        worst['SA'] = min(worst.get('SA', 99), sa)
        worst['AL'] = min(worst.get('AL', 99), al)
        for Z in subsets(ALL6 - X - Y):
            mmi = (S(X | Y) + S(Y | Z) + S(X | Z) - S(X) - S(Y) - S(Z) - S(X | Y | Z))
            worst['MMI'] = min(worst.get('MMI', 99), mmi)
print('1. min slack over all SA / AL / MMI instances (ground set ABCDEO):', worst)

# 4. pairwise MI
mis = [S(frozenset(a)) + S(frozenset(b)) - S(frozenset(a + b)) for a, b in itertools.combinations('ABCDEO', 2)]
print('4. all 15 pairwise mutual informations:', set(mis))

# 2. facets
d = json.load(open(FAC))
order = [frozenset(s) for s in d['subset_order']]
vec = [S(U) for U in order]
orbit_of = {}
for oi, orb in enumerate(d['facet_orbits']):
    for f in orb:
        orbit_of[f] = oi
viol = {}
for fi, c in enumerate(d['facets']):
    val = sum(ci * vi for ci, vi in zip(c, vec))
    if val < 0:
        viol.setdefault(orbit_of[fi], []).append((fi, val))
print('2. violated facets by orbit (orbit index: count, values):')
for oi in sorted(viol):
    print('   orbit', oi, 'size', d['orbit_sizes'][oi], 'violated', len(viol[oi]),
          'values', sorted(set(x[1] for x in viol[oi])))
cyc = {frozenset('ABC'): 1, frozenset('BCD'): 1, frozenset('CDE'): 1, frozenset('ADE'): 1, frozenset('ABE'): 1,
       frozenset('AB'): -1, frozenset('BC'): -1, frozenset('CD'): -1, frozenset('DE'): -1, frozenset('AE'): -1,
       frozenset('ABCDE'): -1}
print('   cyclic inequality value on v:', sum(c * S(U) for U, c in cyc.items()))

# 3. DMP test
def laminar(fam):
    for a, b in itertools.combinations(fam, 2):
        if not (a <= b or b <= a or not (a & b)):
            return False
    return True

def dmp(c):
    neg = [order[i] for i, ci in enumerate(c) if ci < 0]
    for choice in itertools.product([0, 1], repeat=len(neg)):
        fam = [U if ch == 0 else ALL6 - U for U, ch in zip(neg, choice)]
        if laminar(fam):
            return True
    return False

dmp_by_orbit = {}
for oi, orb in enumerate(d['facet_orbits']):
    dmp_by_orbit[oi] = sum(dmp(d['facets'][f]) for f in orb)
print('3. number of facets with a laminar negative family after purification rewriting, by orbit:')
for oi in dmp_by_orbit:
    print('   orbit', oi, 'size', d['orbit_sizes'][oi], 'DMP', dmp_by_orbit[oi])
print('   cyclic inequality DMP?', dmp([cyc.get(U, 0) for U in order]))
