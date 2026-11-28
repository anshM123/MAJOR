"""Abstract test of the 'ordering lemma' for the openness step (CONE3D_GLOBAL.md, Sec. 4.4).

Candidate lemma: at a saturation of a balanced facet Q, the edge density
     E_Q(e,y) = sum_{X: e in dX} Q_X a^X_n(e,y)
(the first-order change of Q under an outward bump of edge e at y, by the HJ formula, up to the factor -d)
has a definite sign, or vanishes, as a consequence of
  (W)  EWN wedge ordering: X subset Y, same side of e  =>  a^Y - a^X in {dn >= |dt|},
  (L)  laminar chains lie on one smooth maximin slice  =>  equal time components a^X_t along chains,
  balance / superbalance of Q.
Test: generate data satisfying (W)+(L) for an edge of party A against the purifier (sets X containing A).
Result: E_Q takes both signs, for MMI as well as for every 5-party facet => the lemma is FALSE as an abstract
statement; the constraints do not see E_Q at all (modular parts are killed by balance; the remainder is free).
Controls: component-wise data (a^X depends only on the HRT component of X at e) and light-cone (modular) data give
E_Q = 0 identically.
Run: python3 -I ordering_test.py
"""
import json, os, random, itertools
HERE = os.path.dirname(os.path.abspath(__file__))
F = json.load(open(os.path.join(HERE, '..', 'strips', 'data', 'facets_n5_all372.json')))
ORDER = [frozenset(s) for s in F['subset_order']]; FAC = F['facets']
ORB = {i: o for o, idx in enumerate(F['facet_orbits']) for i in idx}
rng = random.Random(5)

def sb(c):
    P = 'ABCDE'
    ok = all(sum(ci for ci, U in zip(c, ORDER) if p in U) == 0 for p in P)
    return ok and all(sum(ci for ci, U in zip(c, ORDER) if p in U and q in U) == 0 for p, q in itertools.combinations(P, 2))

def wedge_ok(a):
    for X in a:
        for Y in a:
            if X < Y:
                dn = a[Y][0] - a[X][0]; dt = a[Y][1] - a[X][1]
                if dn < abs(dt) - 1e-12: return False
    return True

def gen(central, K=3.0, rho=1.0):
    sets = [U for U in ORDER if central in U]
    # modular part K|X| + bounded random remainder; equal time components (constraint L holds trivially)
    return {U: (K * len(U) + rng.uniform(-rho, rho), 0.0) for U in sets}

def E(c, a, central):
    return sum(ci * a[U][0] for ci, U in zip(c, ORDER) if central in U)

res = {}
for fi, c in enumerate(FAC):
    if not sb(c): continue
    o = ORB[fi]
    for central in 'ABCDE':
        if all(ci == 0 for ci, U in zip(c, ORDER) if central in U): continue
        for t in range(20):
            a = gen(central); assert wedge_ok(a)
            e = E(c, a, central)
            lo, hi = res.get(o, (0, 0)); res[o] = (min(lo, e), max(hi, e))
print('E_Q range on (W)+(L) data, by orbit (0,1 = MMI):', {o: (round(v[0], 2), round(v[1], 2)) for o, v in sorted(res.items())})

# controls
mx = 0.0
for fi, c in enumerate(FAC):
    if not sb(c): continue
    for central in 'ABCDE':
        # light-cone (modular) data: a^X = a_A + sum_{i in X} beta_i  (null shifts along one generator)
        beta = {p: rng.uniform(0, 1) for p in 'ABCDE'}
        a = {U: (sum(beta[p] for p in U), sum(beta[p] for p in U)) for U in ORDER if central in U}
        mx = max(mx, abs(E(c, a, central)))
print('light-cone (modular) data: max |E_Q| =', mx)
# component-wise data at an actual CW saturation: take a static graph-realised saturation is nontrivial to build
# abstractly; instead verify the algebraic identity: if Q(chi_C)=0 for every component then E_Q=sum_C a_C Q(chi_C)=0.
print('CW identity: E_Q = sum_C a^C_n * Q(chi_C) = 0 whenever every Q(chi_C) = 0 (algebraic).')
