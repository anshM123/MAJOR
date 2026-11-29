"""Three-replica SECTOR LP (commutative relaxation of the degree-6 SDP).

Per site, the commutant of O(3) on (C^3)^{(x)3} is non-commutative.  A commutative family of PSD elements is
given by Gelfand-Tsetlin projectors: for a chain c = "pair {p,q} first", P^c_{j',j} = (pair (p,q) in O(3)-irrep j')
x (all three in irrep j).  j' in {0,1,2}, j in {0,..,3}, labels (0,1),(1,0),(1,1),(1,2),(2,1),(2,2),(2,3).
Tensor products over sites of such projectors (any chain at each site) are PSD, so
      f_b( (x)_s P^{c_s}_{j'_s j_s} ) >= 0     for both blocks b in {zzz, zzzb}.
This is the "twirled three-copy sector LP".  It contains D's two-replica LP (take j summed).
usage: python3 rep3_lp.py n"""
import numpy as np, itertools, sys, time
from scipy.optimize import linprog
import rep3
from rep3 import Relax, DOPS, NM, DIAG2SLOT

LAB = [(0, 1), (1, 0), (1, 1), (1, 2), (2, 1), (2, 2), (2, 3)]


def site_projectors():
    I3 = np.eye(3)
    L = [np.zeros((3, 3)) for _ in range(3)]
    for k, (a, b) in enumerate([(1, 2), (2, 0), (0, 1)]):
        L[k][a, b] = 1; L[k][b, a] = -1

    def emb(l, r):
        ops = [I3, I3, I3]; ops[r] = l
        return np.kron(np.kron(ops[0], ops[1]), ops[2])
    Jtot = [sum(emb(l, r) for r in range(3)) for l in L]
    Ctot = -sum(J @ J for J in Jtot)

    def spec_proj(C, val):
        w, V = np.linalg.eigh(C)
        Vv = V[:, np.abs(w - val) < 1e-8]
        return Vv @ Vv.T
    Ptot = {j: spec_proj(Ctot, j * (j + 1)) for j in range(4)}
    # pseudo-scalar vs j=0: j=0 space is 1-dim (epsilon) -- fine.
    projs, names = [], []
    seen = []
    for (p, q) in [(0, 1), (0, 2), (1, 2)]:
        Jp = [emb(l, p) + emb(l, q) for l in L]
        Cp = -sum(J @ J for J in Jp)
        for (jp, j) in LAB:
            P = spec_proj(Cp, jp * (jp + 1)) @ Ptot[j]
            assert np.allclose(P, P.T) and np.allclose(P @ P, P)
            if np.trace(P) < 0.5:
                continue
            if any(np.allclose(P, S) for S in seen):
                continue
            seen.append(P); projs.append(P); names.append(((p, q), jp, j))
    # add total j=3 and j=0 projectors are already included as (2,3) and (1,0) (chain independent, deduped)
    Dflat = DOPS.reshape(NM, -1).T
    PC = []
    for P in projs:
        c, *_ = np.linalg.lstsq(Dflat, P.ravel(), rcond=None)
        assert np.linalg.norm(Dflat @ c - P.ravel()) < 1e-9
        PC.append(c)
    return np.array(PC), names


PC, PNAMES = site_projectors()
NP = len(PC)


def lp_rows(R):
    """rows: f_b((x)_s P_{l_s}) for sorted label tuples l, both blocks -> matrix (nrows, norb)."""
    n = R.n
    labs = list(itertools.combinations_with_replacement(range(NP), n))
    sel = tuple(np.array(labs).T)
    out = []
    chunk = max(1, int(1.5e7 // (NP ** n)))
    for b in DIAG2SLOT:
        orb = R.blk_orb[b]
        rows = np.zeros((len(labs), R.norb))
        for c0 in range(0, R.norb, chunk):
            nc = min(R.norb, c0 + chunk) - c0
            msk = (orb >= c0) & (orb < c0 + nc)
            Tt = np.zeros((15 ** n, nc))
            Tt[np.where(msk)[0], orb[msk] - c0] = 1.0
            Tt = Tt.reshape([15] * n + [nc])
            for s in range(n):
                Tt = np.tensordot(PC, Tt, axes=([1], [s]))
                Tt = np.moveaxis(Tt, 0, s)
            rows[:, c0:c0 + nc] = Tt[sel]
        out.append(rows)
    return np.vstack(out), labs


def solve_lp(R, rows):
    k = R.norb
    Aeq = np.zeros((1 + len(R.zero_orbits), k)); beq = np.zeros(Aeq.shape[0])
    Aeq[0, R.norm_orb] = 1; beq[0] = 1
    for r, o in enumerate(R.zero_orbits):
        Aeq[1 + r, o] = 1
    keep = np.abs(rows).max(axis=1) > 1e-12
    res = linprog(R.obj, A_ub=-rows[keep], b_ub=np.zeros(keep.sum()), A_eq=Aeq, b_eq=beq,
                  bounds=[(None, None)] * k, method='highs')
    return res


if __name__ == '__main__':
    n = int(sys.argv[1])
    print('%d per-site GT projectors:' % NP, PNAMES)
    t0 = time.time()
    R = Relax(n, reduce=False) if False else Relax(n)
    rows, labs = lp_rows(R)
    print('  %d LP rows (%.1fs)' % (rows.shape[0], time.time() - t0))
    res = solve_lp(R, rows)
    print('n=%d three-replica sector LP min of Q: %s (%s)' % (n, res.fun, res.message))
