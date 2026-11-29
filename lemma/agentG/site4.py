"""Agent G: per-site data for FOUR replicas.

Slots: a0..a3 = 0..3 (copies of z), b0..b3 = 4..7 (copies of zbar).  A per-site moment pattern is a perfect
matching of the 8 slots (105 of them).  For d = 3 they span only a 91-dim space of O(3)-invariants
(14 relations, Lambda^4 C^3 = 0); this is the first replica level where rank constraints appear.

Block types (positions 0..3 = bra, 4..7 = ket; POSMAP[pos] = slot):
  'zzzz'  ket (z z z z)        charge 4
  'zzzb'  ket (z z z zbar)     charge 2   (= partial transpose of 'zzzz' on replica 3)
  'zzbb'  ket (z z zbar zbar)  charge 0
Matrix units of A_4 = End_{O(3)}(V^{(x)4}) = sum_j M_{m_j}, m = (j0:3, j1:6, j2:6, j3:3, j4:1).
"""
import numpy as np, itertools

def all_matchings(pts):
    if not pts:
        return [[]]
    a = pts[0]; out = []
    for k in range(1, len(pts)):
        rest = pts[1:k] + pts[k + 1:]
        for m in all_matchings(rest):
            out.append([(a, pts[k])] + m)
    return out

MATCH = [tuple(sorted(tuple(sorted(p)) for p in m)) for m in all_matchings(list(range(8)))]
MIDX = {m: i for i, m in enumerate(MATCH)}
NM = len(MATCH)  # 105

def act(perm, mi):
    m = MATCH[mi]
    return MIDX[tuple(sorted(tuple(sorted((perm[a], perm[b]))) for a, b in m))]

GROUP = []
for sa in itertools.permutations(range(4)):
    for sb in itertools.permutations(range(4)):
        base = list(sa) + [4 + x for x in sb]
        GROUP.append(base)
        GROUP.append([(x + 4) % 8 for x in base])
GT = np.array([[act(g, mi) for mi in range(NM)] for g in GROUP])  # (1152, 105)
ID = MIDX[((0, 4), (1, 5), (2, 6), (3, 7))]

POSMAP = {
    'zzzz': [4, 5, 6, 7, 0, 1, 2, 3],
    'zzzb': [4, 5, 6, 3, 0, 1, 2, 7],
    'zzbb': [4, 5, 2, 3, 0, 1, 6, 7],
}
REPSYM = {'zzzz': [[0, 1, 2, 3]], 'zzzb': [[0, 1, 2], [3]], 'zzbb': [[0, 1], [2, 3]]}

def posdiag_to_slot(btype):
    """diagram index (matching on positions) -> slot matching index."""
    return np.array([act(POSMAP[btype], mi) for mi in range(NM)])

def diagram_op(mi):
    m = MATCH[mi]
    D = np.zeros((81, 81))
    for idx in itertools.product(range(3), repeat=8):
        if all(idx[a] == idx[b] for a, b in m):
            i = ((idx[0] * 3 + idx[1]) * 3 + idx[2]) * 3 + idx[3]
            j = ((idx[4] * 3 + idx[5]) * 3 + idx[6]) * 3 + idx[7]
            D[i, j] += 1
    return D

def build_site(seed=7):
    DOPS = np.array([diagram_op(mi) for mi in range(NM)])
    flat = DOPS.reshape(NM, -1)
    # independent subset S (greedy) and relations
    S = []
    Q = np.zeros((0, flat.shape[1]))
    for d in range(NM):
        v = flat[d] - (Q.T @ (Q @ flat[d]) if len(Q) else 0)
        if np.linalg.norm(v) > 1e-8:
            S.append(d); Q = np.vstack([Q, v / np.linalg.norm(v)])
    S = np.array(S)
    assert len(S) == 91, len(S)
    U, sv, Vt = np.linalg.svd(flat.T, full_matrices=True)
    REL = Vt[91:]  # (14,105) orthonormal relation basis: sum_d r_d D_d = 0
    assert np.abs(REL @ flat).max() < 1e-9
    # Wedderburn
    rng = np.random.default_rng(seed)
    X = sum(rng.standard_normal() * (DOPS[d] + DOPS[d].T) for d in range(NM))
    w, V = np.linalg.eigh(X)
    groups = []; i = 0
    while i < 81:
        j = i
        while j + 1 < 81 and abs(w[j + 1] - w[i]) < 1e-7:
            j += 1
        groups.append(V[:, i:j + 1]); i = j + 1
    L = [np.zeros((3, 3)) for _ in range(3)]
    for k, (a, b) in enumerate([(1, 2), (2, 0), (0, 1)]):
        L[k][a, b] = 1; L[k][b, a] = -1
    I3 = np.eye(3)
    def emb(l, s):
        ops = [I3] * 4; ops[s] = l
        out = ops[0]
        for o in ops[1:]:
            out = np.kron(out, o)
        return out
    J = [sum(emb(l, s) for s in range(4)) for l in L]
    Cas = -sum(Jk @ Jk for Jk in J)
    projs = {}
    for G in groups:
        dim = G.shape[1]
        jj = int(round((dim - 1) / 2))
        c = np.trace(G.T @ Cas @ G) / dim
        assert abs(c - jj * (jj + 1)) < 1e-6, (dim, c)
        projs.setdefault(jj, []).append(G @ G.T)
    Y = sum(rng.standard_normal() * DOPS[d] for d in range(NM))
    DS = flat[S].T  # (6561, 91)
    WB = {}
    for jj, Ps in projs.items():
        m = len(Ps)
        E = [[None] * m for _ in range(m)]
        E[0][0] = Ps[0]
        for k in range(1, m):
            A = Ps[k] @ Y @ Ps[0]
            c = np.trace(A @ A.T) / np.trace(Ps[k])
            E[k][0] = A / np.sqrt(c); E[0][k] = E[k][0].T
        for k in range(m):
            for i2 in range(m):
                if E[k][i2] is None:
                    E[k][i2] = E[k][0] @ E[0][i2]
        C = np.zeros((m, m, 91))
        for k in range(m):
            for i2 in range(m):
                coef = np.linalg.lstsq(DS, E[k][i2].ravel(), rcond=None)[0]
                assert np.linalg.norm(DS @ coef - E[k][i2].ravel()) < 1e-8
                C[k, i2] = coef
        WB[jj] = (m, E, C)
    return DOPS, S, REL, WB

if __name__ == '__main__':
    DOPS, S, REL, WB = build_site()
    print({j: WB[j][0] for j in WB}, 'sum m^2 =', sum(WB[j][0] ** 2 for j in WB))
    # orbit sizes of H on matchings
    print('H-orbits on matchings:', sorted(len(set(GT[:, d])) for d in [0, ID]))
