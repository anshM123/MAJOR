"""
hexsurf.py -- hyperbolic surfaces with geodesic boundary built from right-angled
hexagons (truncated ideal triangles), and a rigorous enumeration of all closed
geodesics below a length cutoff.

Coordinates.  Fix an ideal triangulation of the punctured surface (punctures =
boundary components).  The orthogeodesic arcs in the classes of its edges cut
the surface into right-angled hexagons; their lengths a_e > 0 are global
coordinates on the Teichmuller space with free boundary lengths
(dim = number of edges = -3 chi).  Any positive vector a is a surface.

Triangulations used: N-fold cyclic covers of the tetrahedron (4 vertices),
giving genus N-1 with four boundaries.  N=1 is the four-holed sphere.

Closed geodesics.  A non-peripheral closed geodesic is in minimal position with
the arcs; its cutting sequence is a cyclic word of left/right turns.  Passing a
hexagon from arc side b to arc side c costs at least the length of the boundary
side between them (common perpendicular).  Hence
    length >= sum of corner boundary-side lengths along the word,
which is additive along prefixes and gives an exact, complete enumeration of
all closed geodesics of length <= L.

Cuts.  For an embedded multicurve, being the frontier of a homology region for
the boundary set U is a Z/2 homology condition.  Arbitrary unions of closed
geodesics with the right Z/2 class are never shorter than E(U) (resolve the
crossings).  So E(U) = shortest path from 0 to t_U in the group of Z/2 classes
with weight m[c] = shortest closed geodesic (incl. peripheral) of class c.
The Z/2 class of a curve is its vector of crossing parities with the arcs.
"""
import math
import itertools
import numpy as np

# --------------------------------------------------------------------------
# SL(2,R) helpers (plain tuples for speed)
# --------------------------------------------------------------------------

def T(d):
    e = math.exp(d / 2)
    return (e, 0.0, 0.0, 1.0 / e)


def K(th):
    c, s = math.cos(th / 2), math.sin(th / 2)
    return (c, s, -s, c)


def mul(A, B):
    a, b, c, d = A
    e, f, g, h = B
    return (a * e + b * g, a * f + b * h, c * e + d * g, c * f + d * h)


def inv(A):
    a, b, c, d = A
    return (d, -b, -c, a)


KQ = K(math.pi / 2)
KPI = K(math.pi)


def length_from_trace(tr):
    t = abs(tr) / 2
    if t <= 1:
        return 0.0
    return 2 * math.acosh(t)


# --------------------------------------------------------------------------
# triangulations: cyclic covers of the tetrahedron
# --------------------------------------------------------------------------
TET_FACES = [(1, 2, 3), (0, 3, 2), (0, 1, 3), (0, 2, 1)]  # oriented boundary of [0123]
TET_EDGES = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]


def tet_cover(N, cocycle):
    """N-fold cyclic cover of the tetrahedron triangulation.
    cocycle[e] in Z_N for e in TET_EDGES: crossing edge (u<v) from the face where it
    is oriented u->v to the face where it is v->u adds cocycle[e] to the sheet.
    Returns dict with:
      tri_vert[t] = (p0,p1,p2) vertex ids (vertices = base vertices; each must lift once)
      tri_edge[t][j] = edge id of side j (p_j -> p_{j+1})
      nbr[t][j] = (t', j')
    """
    eidx = {e: k for k, e in enumerate(TET_EDGES)}
    tris = []
    for k in range(N):
        for f in TET_FACES:
            tris.append((f, k))
    tid = {tk: i for i, tk in enumerate(tris)}
    # for each base face and side, find partner face/side
    side_of = {}
    for fi, f in enumerate(TET_FACES):
        for j in range(3):
            u, v = f[j], f[(j + 1) % 3]
            side_of[(u, v)] = (fi, j)
    nbr = [[None] * 3 for _ in tris]
    tri_edge = [[None] * 3 for _ in tris]
    edge_ids = {}
    for (f, k), t in tid.items():
        fi = TET_FACES.index(f)
        for j in range(3):
            u, v = f[j], f[(j + 1) % 3]
            fj, jj = side_of[(v, u)]
            e = eidx[(min(u, v), max(u, v))]
            c = cocycle[e] % N
            dk = c if u < v else -c
            k2 = (k + dk) % N
            t2 = tid[(TET_FACES[fj], k2)]
            nbr[t][j] = (t2, jj)
            key = frozenset([(t, j), (t2, jj)])
            if key not in edge_ids:
                edge_ids[key] = len(edge_ids)
            tri_edge[t][j] = edge_ids[key]
    tri_vert = [f for (f, k) in tris]
    # base-edge label of each cover edge (useful for symmetric parametrizations)
    base_of_edge = [None] * len(edge_ids)
    sheet_of_edge = [None] * len(edge_ids)
    for (f, k), t in tid.items():
        for j in range(3):
            u, v = f[j], f[(j + 1) % 3]
            e = tri_edge[t][j]
            if base_of_edge[e] is None and u < v:
                base_of_edge[e] = eidx[(u, v)]
                sheet_of_edge[e] = k
    # vertex monodromy check: count corners per vertex
    return dict(N=N, tri_vert=tri_vert, tri_edge=tri_edge, nbr=nbr,
                nE=len(edge_ids), nT=len(tris), tris=tris,
                base_of_edge=base_of_edge, sheet_of_edge=sheet_of_edge)


def find_cocycle(N):
    """cocycle with every vertex monodromy a generator of Z_N."""
    for c in itertools.product(range(N), repeat=6):
        mono = vertex_monodromy(N, c)
        if all(math.gcd(m, N) == 1 for m in mono):
            return c
    return None


def vertex_monodromy(N, c):
    eidx = {e: k for k, e in enumerate(TET_EDGES)}
    mono = [0] * 4
    for f in TET_FACES:
        for j in range(3):
            u, v = f[j], f[(j + 1) % 3]
            # going ccw around vertex v inside face f we cross side (u,v) ... use simple sum:
            # each oriented side u->v of a face contributes +/-c to the monodromy of v.
            e = eidx[(min(u, v), max(u, v))]
            dk = c[e] if u < v else -c[e]
            mono[v] = (mono[v] + dk) % N
    return mono


# --------------------------------------------------------------------------
# geometry
# --------------------------------------------------------------------------

def corner_beta(a_prev, a_cur, a_opp):
    """boundary side between arc sides a_prev and a_cur, opposite arc a_opp."""
    x = (math.cosh(a_opp) + math.cosh(a_prev) * math.cosh(a_cur)) / (math.sinh(a_prev) * math.sinh(a_cur))
    return math.acosh(x)


class Surface:
    def __init__(self, tri, a):
        self.tri = tri
        self.a = np.asarray(a, float)
        nT = tri['nT']
        self.beta = np.zeros((nT, 3))   # beta[t][j]: boundary side at corner p_j
        self.V = [[None] * 3 for _ in range(nT)]
        for t in range(nT):
            ae = [self.a[tri['tri_edge'][t][j]] for j in range(3)]
            for j in range(3):
                self.beta[t][j] = corner_beta(ae[(j - 1) % 3], ae[j], ae[(j + 1) % 3])
            F = (1.0, 0.0, 0.0, 1.0)
            for j in range(3):
                self.V[t][j] = F
                F = mul(F, T(ae[j]))
                F = mul(F, KQ)
                F = mul(F, T(self.beta[t][(j + 1) % 3]))
                F = mul(F, KQ)
            # closure check
            err = min(abs(F[0] - 1) + abs(F[1]) + abs(F[2]) + abs(F[3] - 1),
                      abs(F[0] + 1) + abs(F[1]) + abs(F[2]) + abs(F[3] + 1))
            assert err < 1e-6 * max(1.0, max(abs(x) for x in F)) ** 2, ("hexagon not closed", err, F)
        # transitions: M[t][j] maps coordinates of neighbour across side j into t
        self.M = [[None] * 3 for _ in range(nT)]
        for t in range(nT):
            for j in range(3):
                t2, j2 = tri['nbr'][t][j]
                ae = self.a[tri['tri_edge'][t][j]]
                self.M[t][j] = mul(mul(self.V[t][j], T(ae)), mul(KPI, inv(self.V[t2][j2])))
        # boundary lengths: vertex v -> sum of beta over corners at v
        nV = 1 + max(max(v) for v in tri['tri_vert'])
        self.h = np.zeros(nV)
        for t in range(nT):
            for j in range(3):
                self.h[tri['tri_vert'][t][j]] += self.beta[t][j]
        # Z/2 classes of the boundary curves: edges incident with odd multiplicity
        self.nV = nV
        self.bclass = [0] * nV
        nE = tri['nE']
        inc = np.zeros((nV, nE), int)
        for t in range(nT):
            for j in range(3):
                e = tri['tri_edge'][t][j]
                u = tri['tri_vert'][t][j]
                v = tri['tri_vert'][t][(j + 1) % 3]
                inc[u, e] += 1
                inc[v, e] += 1
        for v in range(nV):
            m = 0
            for e in range(nE):
                if (inc[v, e] // 2) % 2 == 1:   # each edge seen from both triangles
                    m |= (1 << e)
            self.bclass[v] = m

    # ------------------------------------------------------------------
    def word_holonomy(self, states):
        """states: list of (t, entry side) along a closed walk; returns matrix."""
        g = (1.0, 0.0, 0.0, 1.0)
        n = len(states)
        for k in range(n):
            t, s = states[k]
            tn, sn = states[(k + 1) % n]
            # exit side x of t leading to (tn, sn)
            x = None
            for xx in ((s + 1) % 3, (s + 2) % 3):
                if tuple(self.tri['nbr'][t][xx]) == (tn, sn):
                    x = xx
            assert x is not None
            g = mul(g, self.M[t][x])
        return g

    def word_length(self, states):
        g = self.word_holonomy(states)
        return length_from_trace(g[0] + g[3])


def enumerate_geodesics(S, L, include_peripheral=False):
    """All closed geodesics (with both orientations, each once per orientation)
    whose corner lower bound is <= L.  Returns list of (length, class, word)
    where word is the tuple of turn bits starting from canonical state."""
    tri = S.tri
    nT = tri['nT']
    nbr = tri['nbr']
    tedge = tri['tri_edge']
    beta = S.beta
    M = S.M
    out = []
    nstates = 3 * nT
    for s0 in range(nstates):
        t0, e0 = divmod(s0, 3)
        # DFS: (t, entry, cost, g, cls, turns)
        stack = [(t0, e0, 0.0, (1.0, 0.0, 0.0, 1.0), 0, ())]
        while stack:
            t, s, cost, g, cls, turns = stack.pop()
            for bit in (0, 1):
                if bit == 0:
                    x = (s + 1) % 3
                    c = beta[t][(s + 1) % 3]
                else:
                    x = (s + 2) % 3
                    c = beta[t][s]
                nc = cost + c
                if nc > L:
                    continue
                t2, s2 = nbr[t][x]
                if 3 * t2 + s2 < s0:
                    continue  # canonical rotation: s0 is the minimal state
                g2 = mul(g, M[t][x])
                cls2 = cls ^ (1 << tedge[t][x])
                tr2 = turns + (bit,)
                if t2 == t0 and s2 == e0:
                    if include_peripheral or (0 in tr2 and 1 in tr2):
                        out.append((length_from_trace(g2[0] + g2[3]), cls2, s0, tr2))
                stack.append((t2, s2, nc, g2, cls2, tr2))
    # remove duplicates from rotations that start at another occurrence of s0
    seen = {}
    for (l, c, s0, tr) in out:
        key = canonical_key(S, s0, tr)
        if key not in seen:
            seen[key] = (l, c, s0, tr)
    return list(seen.values())


def states_from_turns(S, s0, turns):
    t, s = divmod(s0, 3)
    st = []
    for b in turns:
        st.append((t, s))
        x = (s + 1) % 3 if b == 0 else (s + 2) % 3
        t, s = S.tri['nbr'][t][x]
    return st


def canonical_key(S, s0, turns):
    st = states_from_turns(S, s0, turns)
    n = len(st)
    seq = [3 * t + s for (t, s) in st]
    best = None
    for r in range(n):
        if seq[r] == s0:
            k = tuple(seq[r:] + seq[:r]) + tuple(turns[r:] + turns[:r])
            if best is None or k < best:
                best = k
    return best


def class_minima(S, geos):
    m = {}
    for (l, c, s0, tr) in geos:
        if c not in m or l < m[c][0]:
            m[c] = (l, s0, tr)
    return m


def cut_values(S, geos, targets, peripheral=True):
    """E(t) for each target Z/2 class via shortest paths in the class group."""
    m = {c: v[0] for c, v in class_minima(S, geos).items()}
    if peripheral:
        for v in range(S.nV):
            c = S.bclass[v]
            m[c] = min(m.get(c, math.inf), S.h[v])
    # Dijkstra from 0 over the group generated
    import heapq
    dist = {0: 0.0}
    pq = [(0.0, 0)]
    items = list(m.items())
    while pq:
        d, c = heapq.heappop(pq)
        if d > dist.get(c, math.inf):
            continue
        for (cc, w) in items:
            n2 = c ^ cc
            nd = d + w
            if nd < dist.get(n2, math.inf) - 1e-15:
                dist[n2] = nd
                heapq.heappush(pq, (nd, n2))
    return [dist.get(t, math.inf) for t in targets]


def entropy_vector(S, L):
    """E(i) for i=0..3 and E(ij) for the three pair partitions (01|23, 02|13, 03|12)."""
    geos = enumerate_geodesics(S, L)
    b = S.bclass
    targets = [b[0], b[1], b[2], b[3], b[0] ^ b[1], b[0] ^ b[2], b[0] ^ b[3]]
    return cut_values(S, geos, targets), geos


def internal_cuts(S, L, geos=None):
    """Shortest internal (non-peripheral) Z/2 cycles for the 4 singleton and 3 pair
    classes.  With all boundary lengths = H, E_H is realised iff
    S_int(i) >= H for all i and P_int >= 2H for all pairs."""
    if geos is None:
        geos = enumerate_geodesics(S, L)
    b = S.bclass
    targets = [b[0], b[1], b[2], b[3], b[0] ^ b[1], b[0] ^ b[2], b[0] ^ b[3]]
    return cut_values(S, geos, targets, peripheral=False), geos


def margin(S, L=None, geos=None):
    """min over constraints of (cut - required), with required H=mean boundary."""
    H = S.h.mean()
    if L is None:
        L = 2 * H + 0.5
    E, geos = internal_cuts(S, L, geos)
    m = min(min(E[:4]) - H, min(E[4:]) - 2 * H)
    return m, E, geos


def state_list(S, s0, turns):
    return states_from_turns(S, s0, turns)


def reverse_states(S, st):
    nbr = S.tri['nbr']
    n = len(st)
    rev = []
    for k in range(n):
        t, s = st[k]
        tn, sn = st[(k + 1) % n]
        x = [xx for xx in ((s + 1) % 3, (s + 2) % 3) if tuple(nbr[t][xx]) == (tn, sn)][0]
        rev.append((t, x))
    rev.reverse()
    return rev


def min_rotation(seq):
    n = len(seq)
    return min(tuple(seq[r:] + seq[:r]) for r in range(n))


def unoriented_key(S, st):
    a = min_rotation([3 * t + s for (t, s) in st])
    b = min_rotation([3 * t + s for (t, s) in reverse_states(S, st)])
    return min(a, b)


def distinct_curves(S, geos):
    """dedupe orientations; returns list of dicts(len, cls, states, key)."""
    out = {}
    for (l, c, s0, tr) in geos:
        st = states_from_turns(S, s0, tr)
        k = unoriented_key(S, st)
        if k not in out:
            out[k] = dict(len=l, cls=c, states=st, key=k)
    return list(out.values())


# --------------------------------------------------------------------------
# orthogeodesics (arcs perpendicular to the boundary at both ends)
# --------------------------------------------------------------------------

def mobius(F, z):
    a, b, c, d = F
    if z == math.inf:
        return a / c if c != 0 else math.inf
    den = c * z + d
    return (a * z + b) / den if den != 0 else math.inf


def boundary_line(S, t, j):
    """endpoints (in chart of triangle t) of the boundary side at corner p_j."""
    jm = (j - 1) % 3
    ae = S.a[S.tri['tri_edge'][t][jm]]
    F = mul(mul(S.V[t][jm], T(ae)), KQ)
    return (mobius(F, 0.0), mobius(F, math.inf))


def line_distance(L1, L2):
    """distance between two ultraparallel geodesics given by endpoint pairs."""
    a, b = L1
    # Mobius sending a->0, b->inf : z -> (z-a)/(z-b)
    def f(z):
        if z == math.inf:
            return 1.0
        return (z - a) / (z - b)
    try:
        p, q = f(L2[0]), f(L2[1])
    except ZeroDivisionError:
        return 0.0
    if p * q <= 0 or abs(p - q) < 1e-12 * (abs(p) + abs(q)):
        return 0.0  # intersecting or asymptotic
    p, q = abs(p), abs(q)
    if p > q:
        p, q = q, p
    return math.acosh((q + p) / (q - p))


def shortest_orthogeodesics(S, L, kmax=None):
    """All orthogeodesics with corner lower bound <= L. Returns sorted list of
    lengths (each counted from both ends)."""
    tri = S.tri
    nbr = tri['nbr']
    out = []
    for t0 in range(tri['nT']):
        for j0 in range(3):
            L0 = boundary_line(S, t0, j0)
            # first exit through any arc side x of t0
            for x in range(3):
                # direct termination inside t0 at another boundary side gives the arcs themselves
                g = S.M[t0][x]
                t, s = nbr[t0][x]
                stack = [(t, s, 0.0, g)]
                while stack:
                    t, s, cost, g = stack.pop()
                    # terminate at any boundary side of t
                    for k in range(3):
                        Lk = boundary_line(S, t, k)
                        Lk0 = (mobius(g, Lk[0]), mobius(g, Lk[1]))
                        d = line_distance(L0, Lk0)
                        if d > 0:
                            out.append(d)
                    for bit in (0, 1):
                        if bit == 0:
                            xx = (s + 1) % 3; c = S.beta[t][(s + 1) % 3]
                        else:
                            xx = (s + 2) % 3; c = S.beta[t][s]
                        if cost + c > L:
                            continue
                        t2, s2 = nbr[t][xx]
                        stack.append((t2, s2, cost + c, mul(g, S.M[t][xx])))
            # arcs of t0 itself
    return sorted(out)


# --------------------------------------------------------------------------
# fast C enumerator
# --------------------------------------------------------------------------
import ctypes, os
_lib = None


def _load():
    global _lib
    if _lib is None:
        here = os.path.dirname(os.path.abspath(__file__))
        _lib = ctypes.CDLL(os.path.join(here, 'libwalks.so'))
        _lib.enumerate.restype = ctypes.c_long
    return _lib


def enumerate_fast(S, L, lenmax=None, maxout=4_000_000, excl_peripheral=True, raw=False, maxnodes=3_000_000_000):
    lib = _load()
    tri = S.tri
    nT = tri['nT']
    assert tri['nE'] <= 64
    nbr = np.array([3 * tri['nbr'][t][x][0] + tri['nbr'][t][x][1] for t in range(nT) for x in range(3)], dtype=np.int32)
    edge = np.array([tri['tri_edge'][t][x] for t in range(nT) for x in range(3)], dtype=np.int32)
    beta = np.ascontiguousarray(S.beta.reshape(-1), dtype=np.float64)
    Mf = np.array([S.M[t][x] for t in range(nT) for x in range(3)], dtype=np.float64).reshape(-1)
    if lenmax is None:
        lenmax = L
    while True:
        olen = np.zeros(maxout); ocls = np.zeros(maxout, dtype=np.uint64)
        ost = np.zeros(maxout, dtype=np.int32); onl = np.zeros(maxout, dtype=np.int32)
        otb = np.zeros(maxout, dtype=np.uint64)
        P = lambda arr: arr.ctypes.data_as(ctypes.c_void_p)
        n = lib.enumerate(ctypes.c_int(nT), P(nbr), P(edge), P(beta), P(Mf), ctypes.c_double(L),
                          ctypes.c_long(maxout), P(olen), P(ocls), P(ost), P(onl), P(otb),
                          ctypes.c_int(1 if excl_peripheral else 0), ctypes.c_double(lenmax), ctypes.c_long(maxnodes))
        if n == -2:
            raise RuntimeError("enumeration node budget exceeded")
        if n >= 0:
            break
        maxout *= 4
        if maxout > 40_000_000:
            raise RuntimeError("enumeration too large")
    if raw:
        return olen[:n], ocls[:n], ost[:n], onl[:n], otb[:n]
    out = []
    for k in range(n):
        tb = int(otb[k]); nl = int(onl[k])
        out.append((float(olen[k]), int(ocls[k]), int(ost[k]), tuple((tb >> i) & 1 for i in range(nl))))
    return out


def cut_values_fast(S, L, targets, peripheral=False, lenmax=None):
    olen, ocls, ost, onl, otb = enumerate_fast(S, L, lenmax=lenmax, raw=True)
    m = {}
    if len(olen):
        order = np.argsort(olen)
        cl = ocls[order]; ll = olen[order]
        u, idx = np.unique(cl, return_index=True)
        for c, i in zip(u, idx):
            m[int(c)] = float(ll[i])
    if peripheral:
        for v in range(S.nV):
            c = S.bclass[v]
            m[c] = min(m.get(c, math.inf), S.h[v])
    import heapq
    dist = {0: 0.0}
    pq = [(0.0, 0)]
    items = list(m.items())
    while pq:
        d, c = heapq.heappop(pq)
        if d > dist.get(c, math.inf):
            continue
        for (cc, w) in items:
            n2 = c ^ cc
            nd = d + w
            if nd < dist.get(n2, math.inf) - 1e-15:
                dist[n2] = nd
                heapq.heappush(pq, (nd, n2))
    return [dist.get(t, math.inf) for t in targets], len(olen)


def margin_fast(S, L=None):
    H = S.h.mean()
    if L is None:
        L = 2 * H + 1e-9
    b = S.bclass
    targets = [b[0], b[1], b[2], b[3], b[0] ^ b[1], b[0] ^ b[2], b[0] ^ b[3]]
    E, n = cut_values_fast(S, L, targets)
    return min(min(E[:4]) - H, min(E[4:]) - 2 * H), E


def word_index(S, states):
    nbr = S.tri['nbr']
    n = len(states)
    idx = []
    for k in range(n):
        t, s = states[k]
        tn, sn = states[(k + 1) % n]
        x = [xx for xx in ((s + 1) % 3, (s + 2) % 3) if tuple(nbr[t][xx]) == (tn, sn)][0]
        idx.append(3 * t + x)
    return idx


class WordBatch:
    """vectorised lengths of a fixed list of walks on varying surfaces."""
    def __init__(self, S, words):
        self.groups = {}
        for w, st in enumerate(words):
            idx = word_index(S, st)
            self.groups.setdefault(len(idx), []).append((w, idx))
        self.n = len(words)
        self.g = [(np.array([w for w, _ in v]), np.array([i for _, i in v])) for v in self.groups.values()]

    def lengths(self, S):
        Mt = np.array([S.M[t][x] for t in range(S.tri['nT']) for x in range(3)]).reshape(-1, 2, 2)
        out = np.empty(self.n)
        for wids, idx in self.g:
            P = Mt[idx[:, 0]]
            for k in range(1, idx.shape[1]):
                P = P @ Mt[idx[:, k]]
            tr = np.abs(P[:, 0, 0] + P[:, 1, 1]) / 2
            out[wids] = 2 * np.arccosh(np.maximum(tr, 1.0))
        return out


def basmajian_partial(S, L):
    """Partial sum of Basmajian's identity  l(dC) = sum_orthogeodesics 2 log coth(l/2),
    over orthogeodesics with corner cost <= L (each orthogeodesic found from both ends)."""
    tri = S.tri
    nbr = tri['nbr']
    total = 0.0
    count = 0
    for e in range(tri['nE']):
        total += 2 * math.log(1 / math.tanh(S.a[e] / 2))
        count += 1
    for t0 in range(tri['nT']):
        for j0 in range(3):
            jm = (j0 - 1) % 3
            F = mul(mul(S.V[t0][jm], T(S.a[tri['tri_edge'][t0][jm]])), KQ)
            Fi = inv(F)
            bet = S.beta[t0][j0]
            seen = set()
            for kk in range(3):   # the hexagon's own boundary sides = the triangulation arcs (added above)
                Lo = boundary_line(S, t0, kk)
                po, qo = mobius(Fi, Lo[0]), mobius(Fi, Lo[1])
                if po != math.inf and qo != math.inf:
                    seen.add((round(min(po, qo), 9), round(max(po, qo), 9)))
            for x in range(3):
                g = mul(Fi, S.M[t0][x])
                t, s = nbr[t0][x]
                stack = [(t, s, 0.0, g)]
                while stack:
                    t, s, cost, g = stack.pop()
                    for k in range(3):
                        Lk = boundary_line(S, t, k)
                        p, q = mobius(g, Lk[0]), mobius(g, Lk[1])
                        if p == math.inf or q == math.inf or p * q <= 0:
                            continue
                        foot = math.sqrt(p * q)
                        if not (1.0 <= foot <= math.exp(bet)):
                            continue
                        key = (round(min(p, q), 9), round(max(p, q), 9))
                        if key in seen:
                            continue
                        seen.add(key)
                        pp, qq = sorted((abs(p), abs(q)))
                        if pp < 1e-10 * qq:
                            continue
                        d = math.acosh((qq + pp) / (qq - pp))
                        total += math.log(1 / math.tanh(d / 2))
                        count += 1
                    for bit in (0, 1):
                        if bit == 0:
                            xx = (s + 1) % 3; c = S.beta[t][(s + 1) % 3]
                        else:
                            xx = (s + 2) % 3; c = S.beta[t][s]
                        if cost + c > L:
                            continue
                        t2, s2 = nbr[t][xx]
                        stack.append((t2, s2, cost + c, mul(g, S.M[t][xx])))
    return total, count
