"""Agent I: primal-dual LMI solver (G's pdsolve algorithm: HKM direction, Mehrotra predictor-corrector),
generalised to blocks that depend on a SUBSET of the variables, and robust to a final Cholesky failure.

    min c^T y  s.t.  S_b = F0_b + sum_{i in cols_b} y_i A_{b,i} >= 0
blocks: list of (r, F0 (r,r), cols (int array), Asv (r(r+1)/2, len(cols)) upper-triangle coefficients).
Returns pobj, dobj, y, Xs (X_b = dual matrices; <X_b, S_b-part> pairing as in G's code)."""
import numpy as np, time
from scipy.linalg.blas import dsyrk


def unpack(v, r):
    iu = np.triu_indices(r)
    M = np.zeros((r, r)); M[iu] = v
    return M + M.T - np.diag(np.diag(M))


def wvec(W):
    r = W.shape[0]
    iu = np.triu_indices(r)
    return (2 * W - np.diag(np.diag(W)))[iu]


def full(r, Asv):
    iu = np.triu_indices(r)
    k = Asv.shape[1]
    A = np.zeros((k, r, r)); A[:, iu[0], iu[1]] = Asv.T
    A = A + A.transpose(0, 2, 1); A[:, np.arange(r), np.arange(r)] /= 2
    return A


def solve(blocks, c, c0=0.0, maxit=80, tol=1e-8, verbose=True, y0=None):
    t0 = time.time()
    f = len(c)
    y = np.zeros(f) if y0 is None else y0.copy()
    Xs = [np.eye(b[0]) for b in blocks]
    Ss = [np.eye(b[0]) * max(1.0, 1 - np.linalg.eigvalsh(b[1]).min()) for b in blocks]
    nsum = sum(b[0] for b in blocks)

    def Aop(Ws):
        out = np.zeros(f)
        for b, W in zip(blocks, Ws):
            out[b[2]] += b[3].T @ wvec(W)
        return out

    def Astar(dy):
        return [unpack(b[3] @ dy[b[2]], b[0]) for b in blocks]

    best = None
    for it in range(maxit):
        Fy = [b[1] + unpack(b[3] @ y[b[2]], b[0]) for b in blocks]
        rS = [F - S for F, S in zip(Fy, Ss)]
        rc = c - Aop(Xs)
        mu = sum(np.sum(X * S) for X, S in zip(Xs, Ss)) / nsum
        pobj = c0 + c @ y
        dobj = c0 - sum(np.sum(b[1] * X) for b, X in zip(blocks, Xs))
        pinf = max(np.abs(r).max() for r in rS); dinf = np.abs(rc).max()
        merit = max(pinf, dinf) + abs(pobj - dobj) + mu
        if best is None or merit < best[-1]:
            best = (pobj, dobj, y.copy(), [X.copy() for X in Xs], pinf, dinf, mu, merit)
            best_it = it
        if verbose:
            print('    pd it %2d  pobj %+.8e  dobj %+.8e  mu %.1e  pinf %.1e  dinf %.1e  (%.0fs)' % (
                it, pobj, dobj, mu, pinf, dinf, time.time() - t0), flush=True)
        if mu < tol and pinf < tol and dinf < tol:
            break
        if mu < 1e-11 and it - best_it > 4:
            print('    stop: no progress', flush=True)
            break
        if pobj < -1e3 and it > 8:
            print('    diverging', flush=True)
            break
        try:
            M = np.zeros((f, f))
            Sinv = []
            for b, X, S in zip(blocks, Xs, Ss):
                r, cols = b[0], b[2]
                Lx = np.linalg.cholesky(X)
                Si = np.linalg.inv(S); Si = 0.5 * (Si + Si.T)
                Sinv.append(Si)
                Rs = np.linalg.cholesky(Si)
                A = full(r, b[3])
                Bv = np.einsum('ab,ibc,cd->iad', Lx.T, A, Rs, optimize=True).reshape(len(cols), -1)
                H = dsyrk(1.0, Bv, lower=0)
                H = np.triu(H) + np.triu(H, 1).T
                M[np.ix_(cols, cols)] += H
            Mc = np.linalg.cholesky(M + 1e-14 * np.trace(M) / f * np.eye(f))
        except np.linalg.LinAlgError:
            print('    stop: Cholesky failure', flush=True)
            break
        solveM = lambda v: np.linalg.solve(Mc.T, np.linalg.solve(Mc, v))

        def direction(sigma_mu, corr=None):
            Ts = []
            for X, S, Si, r_ in zip(Xs, Ss, Sinv, rS):
                Ts.append(sigma_mu * Si - X @ r_ @ Si)
            if corr is not None:
                Ts = [T - Ca @ Si for T, Ca, Si in zip(Ts, corr, Sinv)]
            rhs = Aop([0.5 * (T + T.T) for T in Ts]) - c
            dy = solveM(rhs)
            dS = [a + r_ for a, r_ in zip(Astar(dy), rS)]
            dX = []
            for X, S, Si, d in zip(Xs, Ss, Sinv, dS):
                G = sigma_mu * Si - X - X @ d @ Si
                dX.append(0.5 * (G + G.T))
            if corr is not None:
                dX = [dx - 0.5 * (Ca @ Si + (Ca @ Si).T) for dx, Ca, Si in zip(dX, corr, Sinv)]
            return dy, dX, dS

        def maxstep(Ms, dMs):
            a = 1.0
            for Mm, dM in zip(Ms, dMs):
                L = np.linalg.cholesky(Mm)
                Li = np.linalg.inv(L)
                ev = np.linalg.eigvalsh(Li @ dM @ Li.T).min()
                if ev < 0:
                    a = min(a, -1.0 / ev)
            return a
        try:
            dy, dX, dS = direction(0.0)
            ap = min(1.0, 0.98 * maxstep(Xs, dX)); ad = min(1.0, 0.98 * maxstep(Ss, dS))
            mu_aff = sum(np.sum((X + ap * dx) * (S + ad * ds)) for X, dx, S, ds in zip(Xs, dX, Ss, dS)) / nsum
            sigma = min(1.0, (mu_aff / mu) ** 3)
            corr = [dx @ ds for dx, ds in zip(dX, dS)]
            dy, dX, dS = direction(sigma * mu, corr)
            ap = min(1.0, 0.95 * maxstep(Xs, dX)); ad = min(1.0, 0.95 * maxstep(Ss, dS))
        except np.linalg.LinAlgError:
            print('    stop: Cholesky failure (step)', flush=True)
            break
        Xs = [X + ap * d for X, d in zip(Xs, dX)]
        y = y + ad * dy
        Ss = [S + ad * d for S, d in zip(Ss, dS)]
    pobj, dobj, y, Xs, pinf, dinf, mu, merit = best
    return pobj, dobj, y, Xs, dict(pinf=pinf, dinf=dinf, mu=mu)
