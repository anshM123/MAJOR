"""Agent I: symmetry-adapted bases of the FULL per-lambda multiplicity space (x)_s C^{m_{lam_s}} of the
four-replica zzzb block, under H = Stab(lam) x S3(replica), with all isotypic components (not only the
replica-trivial one), so that partial transposes on single sites can be taken.

Conventions: permutations are tuples, (p*q)[i] = p[q[i]].  D(p q) = D(p) D(q) is checked numerically."""
import sys, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/MAJOR/lemma/agentG')
import numpy as np
from math import prod

def compose(p, q):
    return tuple(p[q[i]] for i in range(len(q)))

def inverse(p):
    r = [0] * len(p)
    for i, v in enumerate(p):
        r[v] = i
    return tuple(r)

def partitions(k):
    def rec(k, mx):
        if k == 0:
            yield ()
            return
        for p in range(min(k, mx), 0, -1):
            for rest in rec(k - p, p):
                yield (p,) + rest
    return list(rec(k, k))

def syt(shape):
    """standard Young tableaux: list of dicts box->(row,col) for entries 0..k-1."""
    k = sum(shape)
    out = []
    def rec(t, filled):
        e = len(t)
        if e == k:
            out.append(tuple(t)); return
        for r in range(len(shape)):
            c = filled[r]
            if c < shape[r] and (r == 0 or filled[r - 1] > c):
                filled[r] += 1; t.append((r, c)); rec(t, filled); t.pop(); filled[r] -= 1
    rec([], [0] * len(shape))
    return out

def young_orthogonal(shape):
    """dict perm -> orthogonal matrix, a homomorphism of S_k."""
    k = sum(shape)
    T = syt(shape); idx = {t: a for a, t in enumerate(T)}; d = len(T)
    gens = []
    for i in range(k - 1):
        M = np.zeros((d, d))
        for a, t in enumerate(T):
            (r1, c1), (r2, c2) = t[i], t[i + 1]
            if r1 == r2:
                M[a, a] = 1
            elif c1 == c2:
                M[a, a] = -1
            else:
                rho = (c2 - r2) - (c1 - r1)
                t2 = list(t); t2[i], t2[i + 1] = t2[i + 1], t2[i]
                b = idx[tuple(t2)]
                M[a, a] = 1.0 / rho
                M[b, a] = np.sqrt(1 - 1.0 / rho ** 2)
        s = list(range(k)); s[i], s[i + 1] = s[i + 1], s[i]
        gens.append((tuple(s), M))
    e = tuple(range(k))
    D = {e: np.eye(d)}
    frontier = [e]
    while frontier:
        nf = []
        for g in frontier:
            for s, M in gens:
                h = compose(s, g)
                X = M @ D[g]
                if h in D:
                    assert np.abs(D[h] - X).max() < 1e-10
                else:
                    D[h] = X; nf.append(h)
        frontier = nf
    return D

IRR = {k: [(sh, young_orthogonal(sh)) for sh in partitions(k)] for k in range(1, 5)}

# ---------------- per-site data ----------------
import rep4
MULT = rep4.MULT
_REPM = rep4.REPS['zzzb']          # list over p in [q+(3,) for q in perms(3)] of {j: m x m}
_RPERM = [q for q in itertools.permutations(range(3))]
REP_SITE = {}
for j in MULT:
    D = {p: _REPM[a][j] for a, p in enumerate(_RPERM)}
    # decide homomorphism vs anti-homomorphism
    ok = all(np.abs(D[compose(p, q)] - D[p] @ D[q]).max() < 1e-9 for p in _RPERM for q in _RPERM)
    if not ok:
        okanti = all(np.abs(D[compose(p, q)] - D[q] @ D[p]).max() < 1e-9 for p in _RPERM for q in _RPERM)
        assert okanti
        D = {p: D[inverse(p)] for p in _RPERM}
    for p in _RPERM:
        assert np.abs(D[p] @ D[p].T - np.eye(MULT[j])).max() < 1e-9
    REP_SITE[j] = D

def site_perm_matrix(ms, perm):
    """rho(perm) permuting tensor factors: factor s -> factor perm[s]  (homomorphism)."""
    n = len(ms)
    size = prod(ms)
    idxs = list(itertools.product(*[range(m) for m in ms]))
    pos = {ix: a for a, ix in enumerate(idxs)}
    P = np.zeros((size, size))
    for a, ix in enumerate(idxs):
        new = [None] * n
        for s in range(n):
            new[perm[s]] = ix[s]
        P[pos[tuple(new)], a] = 1
    return P

def groups_of(lam, fixed=()):
    """site groups of equal j, with the sites in `fixed` as singletons."""
    gs = {}
    for s, j in enumerate(lam):
        key = ('f', s) if s in fixed else j
        gs.setdefault(key, []).append(s)
    return [g for g in gs.values()]

def stab_elements(n, groups):
    """all permutations of range(n) preserving each group, with the per-group local perms."""
    out = []
    for locs in itertools.product(*[list(itertools.permutations(range(len(G)))) for G in groups]):
        p = list(range(n))
        for G, l in zip(groups, locs):
            for a in range(len(G)):
                p[G[a]] = G[l[a]]
        out.append((tuple(p), locs))
    return out

def irreps_product(groups):
    """irreps of prod_G S_|G|: list of (label, dim, function locs->matrix)."""
    lists = [IRR[len(G)] for G in groups]
    out = []
    for combo in itertools.product(*lists):
        label = tuple(sh for sh, _ in combo)
        dim = prod(len(next(iter(D.values()))) for _, D in combo)
        def f(locs, combo=combo):
            M = np.ones((1, 1))
            for (sh, D), l in zip(combo, locs):
                M = np.kron(M, D[l])
            return M
        out.append((label, dim, f))
    return out

class IsoBasis:
    """isotypic bases of (x)_s C^{m_s} under Stab(groups) x S3(rep).
    kappas: list of dicts with keys label, d, m, U (N, d, m) -- U[:, a, :] is the a-th component basis."""
    def __init__(self, lam, groups, verbose=False):
        self.lam = lam; ms = [MULT[j] for j in lam]; self.ms = ms
        n = len(lam); N = prod(ms); self.N = N
        # replica rep on N
        Rr = {}
        for p in _RPERM:
            M = np.ones((1, 1))
            for j in lam:
                M = np.kron(M, REP_SITE[j][p])
            Rr[p] = M
        site = stab_elements(n, groups)
        Rs = {p: site_perm_matrix(ms, p) for p, _ in site}
        # check homomorphism of site rep
        for (p, _), (q, _) in itertools.product(site[:6], site[:6]):
            assert np.abs(Rs[compose(p, q)] - Rs[p] @ Rs[q]).max() < 1e-12
        self.kappas = []
        tot = 0
        for (labA, dA, fA) in irreps_product(groups):
            PA = [np.zeros((N, N)) for _ in range(dA)]   # P_{a,0}
            for p, locs in site:
                D = fA(locs)
                for a in range(dA):
                    if D[a, 0] != 0:
                        PA[a] += D[a, 0] * Rs[p]
            PA = [X * dA / len(site) for X in PA]
            for (shB, DB) in IRR[3]:
                dB = len(DB[(0, 1, 2)])
                PB = [sum(DB[p][b, 0] * Rr[p] for p in _RPERM) * dB / 6 for b in range(dB)]
                P11 = PA[0] @ PB[0]
                P11 = 0.5 * (P11 + P11.T)
                w, V = np.linalg.eigh(P11)
                U1 = V[:, w > 0.5]
                m = U1.shape[1]
                if m == 0:
                    continue
                U = np.zeros((N, dA * dB, m))
                for a in range(dA):
                    for b in range(dB):
                        U[:, a * dB + b, :] = PA[a] @ (PB[b] @ U1)
                d = dA * dB
                Uf = U.reshape(N, d * m)
                assert np.abs(Uf.T @ Uf - np.eye(d * m)).max() < 1e-9
                self.kappas.append(dict(label=(labA, shB), d=d, m=m, U=U, triv=(shB == (3,))))
                tot += d * m
        assert tot == N, (tot, N)
        if verbose:
            print('  IsoBasis lam=%s groups=%s: %s' % (lam, groups, [(k['label'], k['d'], k['m']) for k in self.kappas]))
        # check commutant property on a random element
        rng = np.random.default_rng(0)
        Y = self.embed([rng.standard_normal((k['m'], k['m'])) for k in self.kappas])
        for p, _ in site[:4]:
            assert np.abs(Rs[p] @ Y - Y @ Rs[p]).max() < 1e-9
        for p in _RPERM:
            assert np.abs(Rr[p] @ Y - Y @ Rr[p]).max() < 1e-9

    def embed(self, Ys):
        """sum_k sum_a U_a Y_k U_a^T  (unscaled coordinates)."""
        X = np.zeros((self.N, self.N))
        for k, Y in zip(self.kappas, Ys):
            U = k['U']
            for a in range(k['d']):
                X += U[:, a, :] @ Y @ U[:, a, :].T
        return X
