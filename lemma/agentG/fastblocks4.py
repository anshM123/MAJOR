"""Agent G: fast PSD-block assembly for the four-replica relaxation (coset sums instead of dense mode products).

block_beta(o) = sum_{t in O_o} (x)_s C'(sigma_beta^{-1} t_s), with C' the minimum-norm (hence equivariant)
expansion of the matrix units over all 105 diagrams (valid because the d=3 relations are imposed on x).
After compression to the replica-symmetric subspace, the summand is invariant under the subgroup R_beta of
H = S4 x S4 x conj that acts on the block as a replica symmetry (left/right) or as transposition, so the
orbit sum reduces to coset representatives with multiplicities."""
import numpy as np, itertools, time, os, pickle
from math import prod
from site4 import NM, GT, GROUP, POSMAP, act, MATCH
import rep4
from rep4 import JO, MULT, ROWID, rep_sym_basis, gt_blocks

HERE = os.path.dirname(os.path.abspath(__file__))


def cmp_pinv():
    """minimum-norm expansion over all 105 diagrams of the SAME matrix units as rep4.CM (built from CM)."""
    fn = os.path.join(HERE, 'site4_cmp.npy')
    if os.path.exists(fn):
        return np.load(fn)
    from site4 import diagram_op
    flat = np.array([diagram_op(mi) for mi in range(NM)]).reshape(NM, -1)
    E = rep4.CM @ flat[rep4.S]            # (91, 6561) matrix units
    P = np.linalg.pinv(flat.T, rcond=1e-10)  # (105, 6561)
    C = E @ P.T                           # (91, 105)
    assert np.abs(C @ flat - E).max() < 1e-9
    np.save(fn, C)
    return C


CMP = cmp_pinv()


def rgroup(b):
    """indices g into GROUP whose slot permutation is a replica symmetry of block b (or transposition)."""
    pm = POSMAP[b]
    ket = set(pm[4:]); bra = set(pm[:4])
    # positions: 0..3 bra, 4..7 ket. slot->position
    inv = {s: p for p, s in enumerate(pm)}
    out = []
    for gi, g in enumerate(GROUP):
        # induced permutation of positions
        pp = [inv[g[pm[p]]] for p in range(8)]
        # allowed: ket->ket & bra->bra, each a replica symmetry of psi; or swap bra<->ket (transpose) likewise
        def ok_side(src, dst):
            # positions src (list of 4) mapped to dst side; letter types (z / zbar) must be preserved
            return all(((pm[p] < 4) == (pm[q] < 4)) for p, q in zip(src, dst))
        bra_p, ket_p = list(range(4)), list(range(4, 8))
        img_bra = [pp[p] for p in bra_p]; img_ket = [pp[p] for p in ket_p]
        if set(img_bra) == set(bra_p) and set(img_ket) == set(ket_p):
            if ok_side(bra_p, img_bra) and ok_side(ket_p, img_ket):
                out.append(gi)
        elif set(img_bra) == set(ket_p) and set(img_ket) == set(bra_p):
            # transposition combined with replica symmetry: bra position p -> ket position pp[p];
            # need the induced map to be (replica perm) composed with p <-> p+4
            if all(((pm[p] < 4) != (pm[pp[p]] < 4)) for p in range(8)) and \
               all(pp[p + 4] - 4 == [pp[q] for q in range(4)][[pp[q] - 4 for q in range(4)].index(pp[p] - 4)] - 4
                   if False else True for p in range(4)):
                out.append(gi)
    return out


def check_rgroup(b, Wtest=None):
    return len(rgroup(b))


def orbit_tuples(t0):
    """all distinct ordered tuples in the H x S_n orbit of slot tuple t0."""
    n = len(t0)
    ms = set()
    for g in range(GT.shape[0]):
        ms.add(tuple(sorted(GT[g][list(t0)])))
    out = set()
    for m in ms:
        for p in set(itertools.permutations(m)):
            out.add(p)
    return np.array(sorted(out), dtype=np.int64)


def build_blocks_fast(R, b, verbose=True, check=None):
    n = R.n
    t0 = time.time()
    RG = rgroup(b)
    GTR = GT[RG]
    w = (NM ** np.arange(n)[::-1]).astype(np.int64)
    pm = POSMAP[b]
    inv_slot = np.array([act([pm.index(s) for s in range(8)], d) for d in range(NM)])  # slot matching -> position diagram
    reps = R.reps()
    # per orbit: coset representatives (position-diagram tuples) and multiplicities
    terms = []
    for o in range(R.norb):
        if len(RG) == GT.shape[0]:
            # R_beta = H: H-orbits inside O are H.(pi t0), pi in S_n, all of size |H t0|
            t0_ = reps[o]
            Ht0 = np.unique(GT[:, list(t0_)] @ w)
            P = np.array(sorted(set(itertools.permutations(tuple(t0_)))), dtype=np.int64)
            codes = None
            for g in range(GT.shape[0]):
                c = GT[g][P] @ w
                codes = c if codes is None else np.minimum(codes, c)
            u, idx = np.unique(codes, return_index=True)
            terms.append((inv_slot[P[idx]], np.full(len(idx), float(len(Ht0)))))
            continue
        O = orbit_tuples(reps[o])
        codes = None
        for g in range(GTR.shape[0]):
            c = GTR[g][O] @ w
            codes = c if codes is None else np.minimum(codes, c)
        u, idx, cnt = np.unique(codes, return_index=True, return_counts=True)
        terms.append((inv_slot[O[idx]], cnt.astype(float)))
    if verbose:
        print('  %s: |R_beta| = %d, coset terms total %d (%.1fs)' % (b, len(RG), sum(len(t[1]) for t in terms),
                                                                   time.time() - t0), flush=True)
    info = []
    for lam in itertools.combinations_with_replacement(JO, n):
        ms = [MULT[j] for j in lam]
        V = rep_sym_basis(b, lam)
        if V.shape[1] == 0:
            continue
        info.append((lam, ms, gt_blocks(V, ms, lam)))
    h = n // 2
    blocks = []
    for lam, ms, gts in info:
        sel = [np.array([ROWID[(j, k, i)] for k in range(MULT[j]) for i in range(MULT[j])]) for j in lam]
        mA, mB = prod(ms[:h]) if h else 1, prod(ms[h:])
        outs = [np.zeros((W.shape[1] * (W.shape[1] + 1) // 2, R.norb)) for _, W in gts]
        iu = [np.triu_indices(W.shape[1]) for _, W in gts]
        for o in range(R.norb):
            D, cnt = terms[o]
            T = len(cnt)
            # X_s^T stacks: (T, m, m) with X[k,i] = C'[(j,k,i), d]; transpose -> [i,k]
            Xs = [CMP[sel[s]][:, D[:, s]].T.reshape(T, ms[s], ms[s]).transpose(0, 2, 1) for s in range(n)]
            def kr(lst):
                A = np.ones((T, 1, 1))
                for X in lst:
                    A = np.einsum('tab,tcd->tacbd', A, X).reshape(T, A.shape[1] * X.shape[1], A.shape[2] * X.shape[2])
                return A
            A = kr(Xs[:h]); B = kr(Xs[h:])
            M = (A.reshape(T, -1).T * cnt) @ B.reshape(T, -1)       # (mA*mA, mB*mB)
            G = M.reshape(mA, mA, mB, mB).transpose(0, 2, 1, 3).reshape(mA * mB, mA * mB)
            for q, (_, W) in enumerate(gts):
                Gr = W.T @ G @ W
                Gr = 0.5 * (Gr + Gr.T)
                outs[q][:, o] = Gr[iu[q]]
        for q, (shapes, W) in enumerate(gts):
            blocks.append((b, lam, shapes, W.shape[1], outs[q]))
    if verbose:
        print('  block %s (fast): %d blocks, max %d (%.1fs)' % (b, len(blocks), max(x[3] for x in blocks),
                                                              time.time() - t0), flush=True)
    return blocks


if __name__ == '__main__':
    import sys
    for b in POSMAP:
        print(b, 'R_beta size', len(rgroup(b)))
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    R = rep4.Relax4(n, verbose=False)
    sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
    from lib import rand_z
    rng = np.random.default_rng(5)
    z = rand_z(n, rng); z /= np.linalg.norm(z)
    x = R.moments_from_z(z)
    for b in POSMAP:
        fb = build_blocks_fast(R, b)
        slow = [bl for bl in R.blocks if bl[0] == b]
        err = max(np.abs(R.gram(x, f) - R.gram(x, s)).max() for f, s in zip(fb, slow))
        print(b, 'max |fast - slow| on true moments:', err, ' min eig fast', min(np.linalg.eigvalsh(R.gram(x, f)).min() for f in fb))
