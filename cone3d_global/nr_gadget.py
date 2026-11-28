"""Graph-gadget proof of the null-reduction and majorization properties: numerical check.

Claim (CONE3D_GLOBAL.md, Prop. N): let Q be a superbalanced RT (min-cut) inequality on parties A,B_1..B_m with
purifier O, and G0 any graph. Build G' from G0 by
   (i)  adding edges B_i--O of weight c_i = S_G0(B_i),
   (ii) turning each terminal B_i into an internal vertex u_i,
   (iii) adding new terminals B_i' with edges B_i'--u_i and u_i--A of weight M > total weight.
Then  Q(S_G') = Q_{down A}(S_G0)  (null reduction on A), so Q_{down A} >= 0 on every graph vector.
Special case: G0 = star (hub h; h-A weight t, h-O weight w, h-B_i weight b_i) gives
   Q(S_G') = -sum_X Q_X (b(X)-tau)_+ with tau = w - t, i.e. the GHH majorization test.
No contraction map is used.
Checks:
 1. exact identity Q(S_G') = Q_{down A}(S_G0) for random G0, all superbalanced 5-party facets, all central parties;
 2. Q_{down A}(S_G0) >= 0 (consequence);
 3. control: a superbalanced non-inequality (difference of facets) is violated by some G0 null reduction,
    i.e. the gadget does not 'prove' false statements;
 4. majorization test directly, random b, all facets/central parties.
Run: python3 -I nr_gadget.py
"""
import itertools, json, os, random
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, '..', 'strips', 'data', 'facets_n5_all372.json')))
ORDER = [frozenset(s) for s in d['subset_order']]
P = 'ABCDE'
IDX = {s: i for i, s in enumerate(ORDER)}

def mincut_vector(nv, edges, term):
    """nv vertices, edges (a,b,w), term: dict party->vertex, plus 'O'. Internal = others.
    Returns dict subset->min cut, by brute force over internal assignments."""
    tv = set(term.values())
    internal = [v for v in range(nv) if v not in tv]
    E = np.array([(a, b) for a, b, w in edges]); W = np.array([w for a, b, w in edges])
    k = len(internal)
    assign = np.array(list(itertools.product([0, 1], repeat=k)), dtype=np.int8) if k else np.zeros((1, 0), np.int8)
    out = {}
    for X in ORDER:
        side = np.zeros((assign.shape[0], nv), dtype=np.int8)
        for p in P:
            if p in term and p in X:
                side[:, term[p]] = 1
        side[:, internal] = assign
        cut = ((side[:, E[:, 0]] != side[:, E[:, 1]]) * W).sum(axis=1)
        out[X] = cut.min()
    return out

def random_graph(rng, k0=4, p=0.6):
    # terminals A..E = 0..4, O = 5, internal 6..6+k0-1
    nv = 6 + k0
    edges = []
    for a in range(nv):
        for b in range(a + 1, nv):
            if (a >= 6 or b >= 6) and rng.random() < p:
                edges.append((a, b, rng.uniform(0.1, 2.0)))
            elif a < 6 and b < 6 and rng.random() < 0.15:
                edges.append((a, b, rng.uniform(0.1, 1.0)))
    term = {p: i for i, p in enumerate(P)}; term['O'] = 5
    return nv, edges, term

def gadget(nv, edges, term, S0, central):
    others = [p for p in P if p != central]
    M = 10.0 * (sum(w for _, _, w in edges) + sum(S0[frozenset(p)] for p in others) + 1)
    new_edges = list(edges)
    O = term['O']
    for p in others:                       # (i) B_i -- O with weight S0(B_i)
        new_edges.append((term[p], O, S0[frozenset(p)]))
    nterm = {central: term[central], 'O': O}  # (ii) old B_i vertices become internal
    v = nv
    for p in others:                       # (iii) new terminal B_i' and M-edges
        new_edges.append((v, term[p], M)); new_edges.append((term[p], term[central], M))
        nterm[p] = v; v += 1
    return v, new_edges, nterm

def Qval(c, S):
    return sum(ci * S[U] for ci, U in zip(c, ORDER))

def null_red(c, central):
    return [ci if central in U else 0 for ci, U in zip(c, ORDER)]

def superbalanced(c):
    for p in P:
        if sum(ci for ci, U in zip(c, ORDER) if p in U) != 0: return False
    for p, q in itertools.combinations(P, 2):
        if sum(ci for ci, U in zip(c, ORDER) if p in U and q in U) != 0: return False
    return True

rng = random.Random(1)
SB = [i for i, c in enumerate(d['facets']) if superbalanced(d['facets'][i])]
print('superbalanced facets:', len(SB), 'of', len(d['facets']))

# 1-2
maxdiff, minNR, n = 0.0, 1e9, 0
for trial in range(12):
    nv, edges, term = random_graph(rng)
    S0 = mincut_vector(nv, edges, term)
    for central in P:
        nv2, e2, t2 = gadget(nv, edges, term, S0, central)
        S2 = mincut_vector(nv2, e2, t2)
        for fi in SB:
            c = d['facets'][fi]
            lhs = Qval(c, S2); rhs = Qval(null_red(c, central), S0)
            maxdiff = max(maxdiff, abs(lhs - rhs)); minNR = min(minNR, rhs); n += 1
print(f'1. max |Q(S_gadget) - Q_downA(S_G0)| over {n} (graph, central, facet) triples: {maxdiff:.2e}')
print(f'2. min Q_downA(S_G0): {minNR:.3e}  (claim: >= 0)')

# 3. control: superbalanced differences of facets that are NOT valid: find a graph violating their null reduction
viol = 0; tested = 0
for trial in range(40):
    i, j = rng.sample(SB, 2)
    c = [a - b for a, b in zip(d['facets'][i], d['facets'][j])]
    tested += 1
    found = False
    for g in range(8):
        nv, edges, term = random_graph(rng)
        S0 = mincut_vector(nv, edges, term)
        for central in P:
            nr = Qval(null_red(c, central), S0)
            if nr < -1e-9:
                nv2, e2, t2 = gadget(nv, edges, term, S0, central)
                S2 = mincut_vector(nv2, e2, t2)
                assert abs(Qval(c, S2) - nr) < 1e-7
                found = True; break
        if found: break
    viol += found
print(f'3. control: {viol}/{tested} random superbalanced non-inequalities Q_i - Q_j have a graph with Q_downA < 0;'
      ' in each case the gadget graph itself violates Q (identity holds)')

# 4. majorization test directly
bad = 0; checks = 0
for fi in SB:
    c = d['facets'][fi]
    for central in P:
        L = []; R = []
        for ci, U in zip(c, ORDER):
            if central in U and ci != 0:
                (L if ci > 0 else R).extend([U - {central}] * abs(ci))
        for r in range(30):
            b = {p: rng.uniform(0.01, 5) for p in P}
            x = sorted([sum(b[p] for p in U) for U in L], reverse=True)
            y = sorted([sum(b[p] for p in U) for U in R], reverse=True)
            checks += 1
            if abs(sum(x) - sum(y)) > 1e-9 or any(sum(x[:k]) > sum(y[:k]) + 1e-9 for k in range(1, len(x) + 1)):
                bad += 1
print(f'4. majorization test (RHS majorizes LHS), {checks} random checks: failures = {bad}')
