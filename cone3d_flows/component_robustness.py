"""Test of the component-robustness theorem (CONE3D_FLOWS.md, Sec. 4) in its
simplest exactly solvable arena: vacuum AdS3 / hyperbolic disc, parties = unions
of boundary arcs, RT surfaces = non-crossing geodesic matchings.

Claim tested (combinatorial core of Theorem A):
  Let S0(X) = min over non-crossing matchings M of the endpoints of X of
  sum_{(p,q) in M} l_pq.  Perturb every *component* (chord) weight
  l_pq -> l_pq + eta*r_pq.  For |eta| below a configuration-dependent gap the
  perturbed vector equals the min-cut vector of a positive graph, so it obeys
  every RT inequality, INCLUDING facets saturated at eta=0 and including
  configurations sitting exactly on phase transitions (ties).
Controls (must fail):
  (a) perturbing the entropies region-by-region, S(X) -> S(X)+eta*r_X;
  (b) large eta componentwise (gap exceeded).
Run: python3 -I component_robustness.py
"""
import json, itertools, math, random, sys, os

HERE = os.path.dirname(os.path.abspath(__file__))
F = json.load(open(os.path.join(HERE, '..', 'strips', 'data', 'facets_n5_all372.json')))
ORDER = F['subset_order']
FACETS = F['facets']
ORBITS = F['facet_orbits']
ORB_OF = {}
for o, idx in enumerate(ORBITS):
    for i in idx:
        ORB_OF[i] = o
PARTIES = 'ABCDE'


def endpoints(labels, X):
    """labels: party label of each arc (arc k between point k and k+1).
    Return indices of points where membership in X changes."""
    m = len(labels)
    inX = [lab in X for lab in labels]
    return [k for k in range(m) if inX[k - 1] != inX[k]]


def all_matchings(pts):
    """All non-crossing perfect matchings of the cyclically ordered list pts."""
    if not pts:
        return [[]]
    out = []
    p = pts[0]
    for j in range(1, len(pts), 2):
        inner = pts[1:j]
        outer = pts[j + 1:]
        for a in all_matchings(inner):
            for b in all_matchings(outer):
                out.append([(p, pts[j])] + a + b)
    return out


MCACHE = {}


def matchings(pts):
    key = tuple(pts)
    if key not in MCACHE:
        MCACHE[key] = all_matchings(list(pts))
    return MCACHE[key]


def entropy_vector(labels, L):
    vec, opt = [], []
    for X in ORDER:
        pts = endpoints(labels, X)
        Ms = matchings(pts)
        vals = [sum(L[min(a, b)][max(a, b)] for a, b in M) for M in Ms]
        v = min(vals)
        vec.append(v)
        opt.append([M for M, w in zip(Ms, vals) if w <= v + 1e-9])
    return vec, opt


def margins(vec):
    return [sum(c * s for c, s in zip(f, vec)) for f in FACETS]


def chord_lengths(theta, delta=1e-3):
    m = len(theta)
    L = [[0.0] * m for _ in range(m)]
    for i in range(m):
        for j in range(i + 1, m):
            d = abs(theta[i] - theta[j])
            L[i][j] = 2 * math.log(2 * abs(math.sin(d / 2)) / delta)
    return L


def random_config(rng, m):
    # minimum angular separation 0.05 so that all regulated chord weights are
    # positive (delta = 1e-3); closer points make the cutoff unphysical
    while True:
        theta = sorted(rng.uniform(0, 2 * math.pi) for _ in range(m))
        gaps = [(theta[(k + 1) % m] - theta[k]) % (2 * math.pi) for k in range(m)]
        if min(gaps) > 0.05:
            break
    labels = [rng.choice('ABCDEO') for _ in range(m)]
    return theta, labels


def regular_config(rng, m):
    theta = [2 * math.pi * k / m for k in range(m)]
    labels = [rng.choice('ABCDEO') for _ in range(m)]
    return theta, labels


def perturbed_component(L, r, eta):
    m = len(L)
    return [[L[i][j] + (eta * r[(i, j)] if j > i else 0.0) for j in range(m)] for i in range(m)]


def directional(opt, r):
    """First-order change predicted by the theorem: min over optimal matchings."""
    return [min(sum(r[(min(a, b), max(a, b))] for a, b in M) for M in ms) for ms in opt]


def run(nconf=300, seed=1, kinds=('random', 'regular')):
    rng = random.Random(seed)
    stats = {}
    for kind in kinds:
        worst_comp_small = 0.0
        worst_comp_dir = 0.0
        worst_region = 0.0
        worst_comp_large = 0.0
        nsat = 0
        nties = 0
        for c in range(nconf):
            m = rng.choice([6, 7, 8, 9, 10])
            theta, labels = (random_config if kind == 'random' else regular_config)(rng, m)
            if len(set(labels) - {'O'}) < 3:
                continue
            L = chord_lengths(theta)
            S0, opt = entropy_vector(labels, L)
            mar0 = margins(S0)
            assert min(mar0) > -1e-9, ('static vector outside cone?', min(mar0))
            sat = [i for i, v in enumerate(mar0) if abs(v) < 1e-9]
            nsat += len(sat)
            nties += sum(1 for ms in opt if len(ms) > 1)
            # gap: smallest positive excess of a non-optimal matching / unsaturated margin
            for trial in range(4):
                r = {(i, j): rng.uniform(-1, 1) for i in range(m) for j in range(i + 1, m)}
                # exact directional derivative on saturated facets (theorem: >= 0)
                D = directional(opt, r)
                for i in sat:
                    worst_comp_dir = min(worst_comp_dir, sum(cf * d for cf, d in zip(FACETS[i], D)))
                # small componentwise perturbation, recomputed from scratch (full min)
                for eta in (1e-6, 1e-4):
                    Sp, _ = entropy_vector(labels, perturbed_component(L, r, eta))
                    worst_comp_small = min(worst_comp_small, min(margins(Sp)) / eta)
                # large componentwise perturbation (control b)
                Sp, _ = entropy_vector(labels, perturbed_component(L, r, 3.0))
                worst_comp_large = min(worst_comp_large, min(margins(Sp)))
                # region-wise perturbation (control a)
                rr = [rng.uniform(-1, 1) for _ in ORDER]
                Sr = [s + 1e-4 * x for s, x in zip(S0, rr)]
                worst_region = min(worst_region, min(margins(Sr)) / 1e-4)
        stats[kind] = dict(saturated_facet_instances=nsat, tied_regions=nties,
                           min_dir_derivative_on_saturated=worst_comp_dir,
                           min_margin_over_eta_componentwise_small=worst_comp_small,
                           min_margin_componentwise_eta3=worst_comp_large,
                           min_margin_over_eta_regionwise=worst_region)
    return stats


def adversarial(nconf=60, seed=7, iters=300):
    """Hill-climb r to minimise the directional derivative on saturated facets."""
    rng = random.Random(seed)
    worst = 0.0
    tried = 0
    for c in range(nconf):
        m = rng.choice([8, 9, 10])
        theta, labels = (random_config if c % 2 else regular_config)(rng, m)
        if len(set(labels) - {'O'}) < 4:
            continue
        L = chord_lengths(theta)
        S0, opt = entropy_vector(labels, L)
        sat = [i for i, v in enumerate(margins(S0)) if abs(v) < 1e-9 and ORB_OF[i] != 2]
        if not sat:
            continue
        tried += 1
        keys = [(i, j) for i in range(m) for j in range(i + 1, m)]
        r = {k: rng.uniform(-1, 1) for k in keys}

        def obj(rr):
            D = directional(opt, rr)
            return min(sum(cf * d for cf, d in zip(FACETS[i], D)) for i in sat)
        best = obj(r)
        for it in range(iters):
            k = rng.choice(keys)
            old = r[k]
            r[k] = max(-1, min(1, old + rng.gauss(0, 0.5)))
            v = obj(r)
            if v <= best:
                best = v
            else:
                r[k] = old
        worst = min(worst, best)
    return dict(configs_with_saturated_balanced_facets=tried, min_adversarial_dir_derivative=worst)


if __name__ == '__main__':
    st = run()
    for k, v in st.items():
        print(k)
        for a, b in v.items():
            print('   %-45s %s' % (a, b))
    print('adversarial', adversarial())
