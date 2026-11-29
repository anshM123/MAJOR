"""Explicit SDP (Clarabel via cvxpy) for the replica relaxation, small k only.  Cross-checks admm.py.

Variables: reduced symmetric blocks of each family (upper-triangular parametrisation).  Constraints built by
applying the forward maps to unit vectors.
"""
import sys, time, itertools
import numpy as np
import scipy.sparse as sp
import cvxpy as cp
import relax, admm

def build(R, S):
    # enumerate variables
    var = []  # (fam, lam, i, j)
    for f in R.fams:
        F = S.F[f]
        for lam in F.lams:
            m = F.B[lam].shape[1]
            for i in range(m):
                for j in range(i, m):
                    var.append((f, lam, i, j))
    nv = len(var)
    print('variables', nv, flush=True)
    # map unit var -> full tensors
    def unit_full(v):
        f, lam, i, j = v
        F = S.F[f]
        Y = {l: np.zeros((F.B[l].shape[1],) * 2) for l in F.lams}
        Y[lam][i, j] = 1.0; Y[lam][j, i] = 1.0
        return f, F.embed(Y)
    # equality rows
    eq_cols = []
    gram_cols = []
    obj = np.zeros(nv)
    t0 = time.time()
    for vi, v in enumerate(var):
        f, T = unit_full(v)
        X = {g: (T if g == f else np.zeros(R.shape)) for g in R.fams}
        # equalities (use unscaled full X)
        ev = []
        for eq in S.eqs:
            acc = None
            for (g, mats, c) in eq:
                if g != f:
                    continue
                term = c * relax.apply_kron(mats, T)
                acc = term if acc is None else acc + term
            if acc is None:
                acc = np.zeros(relax.apply_kron(eq[0][1], np.zeros(R.shape)).shape)
            ev.append(acc.ravel())
        ev.append(np.array([np.sum(R.tauvec * X[R.obj_fam])]))
        eq_cols.append(np.concatenate(ev))
        obj[vi] = R.objective(X)
        # gram blocks
        gc = []
        for g in R.gram:
            Ys = R.gram_forward(g, X)
            gc.append(Ys)
        gram_cols.append(gc)
        if vi % 200 == 0:
            print(' col', vi, time.time() - t0, flush=True)
    Aeq = np.stack(eq_cols, 1)
    beq = np.zeros(Aeq.shape[0]); beq[-1] = 1.0
    # drop zero / dependent rows
    keep = np.abs(Aeq).sum(1) > 1e-12
    Aeq = Aeq[keep]; beq = beq[keep]
    # orthonormalise rows (remove dependencies)
    U, s, Vt = np.linalg.svd(np.hstack([Aeq, beq[:, None]]), full_matrices=False)
    rk = (s > 1e-9 * s[0]).sum()
    # use rows of Vt
    Wt = (U[:, :rk].T @ np.hstack([Aeq, beq[:, None]]))
    Aeq2 = Wt[:, :-1]; beq2 = Wt[:, -1]
    print('equalities', Aeq.shape, 'rank', rk, flush=True)
    # PSD blocks
    blocks = []
    for gi, g in enumerate(R.gram):
        Rr = g['R']; blk = g['blk']
        for nu in g['nu']:
            sl = tuple(slice(blk[l][b][0], blk[l][b][0] + blk[l][b][1] ** 2) for l, b in enumerate(nu))
            ms = [blk[l][b][1] for l, b in enumerate(nu)]
            P = int(np.prod(ms)); L = len(ms)
            perm_axes = [2 * l for l in range(L)] + [2 * l + 1 for l in range(L)]
            n = Rr * P
            cols = np.zeros((n * n, nv))
            for vi in range(nv):
                Mbig = np.zeros((n, n))
                for e, (i, j, fam, mats, w) in enumerate(g['entries']):
                    Sb = gram_cols[vi][gi][e][sl].reshape([x for m in ms for x in (m, m)]).transpose(perm_axes).reshape(P, P) / w
                    Mbig[i * P:(i + 1) * P, j * P:(j + 1) * P] = Sb
                    if i != j:
                        Mbig[j * P:(j + 1) * P, i * P:(i + 1) * P] = Sb.T
                cols[:, vi] = (0.5 * (Mbig + Mbig.T)).ravel()
            if np.abs(cols).max() < 1e-13:
                continue
            blocks.append((n, sp.csr_matrix(np.where(np.abs(cols) > 1e-13, cols, 0))))
    print('psd blocks', len(blocks), 'max size', max(b[0] for b in blocks), flush=True)
    return var, obj, Aeq2, beq2, blocks

def solve(R, S, extra=None):
    var, obj, Aeq, beq, blocks = build(R, S)
    x = cp.Variable(len(var))
    cons = [Aeq @ x == beq]
    for n, A in blocks:
        M = cp.reshape(A @ x, (n, n), order='C')
        cons.append(0.5 * (M + M.T) >> 0)
    prob = cp.Problem(cp.Minimize(obj @ x), cons)
    t0 = time.time()
    val = prob.solve(solver=cp.CLARABEL, verbose=False)
    print('status', prob.status, 'value', val, 'time', time.time() - t0, flush=True)
    return val, x.value, var

if __name__ == "__main__":
    k = int(sys.argv[1]); mode = sys.argv[2]; t = float(sys.argv[3])
    ns = tuple(int(x) for x in sys.argv[4].split(',')) + (2,) if len(sys.argv) > 4 else (3,) * k + (2,)
    if mode == 'tomar':
        gcs = admm.tomar_classes(); fams = ['aaab', 'aabb', 'abbb']
    elif mode == 'full':
        gcs = relax.all_gram_classes(4, [(), (3,), (2, 3)]); fams = None
    elif mode == 'psd':
        gcs = [((), ['aaab']), ((), ['aabb']), ((), ['bbba'])]; fams = ['aaab', 'aabb', 'abbb']
    R = relax.Relaxation(ns, 4, families=fams, gram_classes=gcs, t=t)
    S = admm.Solver(R)
    solve(R, S)
