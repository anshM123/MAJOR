"""Agent G: a small dense primal barrier (path-following) LMI solver for moment relaxations with a dense
coefficient matrix and many moderate PSD blocks (Clarabel's sparse KKT does not fit in memory there).

    minimise c^T x   s.t.  E x = e,   F_b(x) = sum_o x_o F_{b,o}  >= 0   (block rows = upper-triangle entries)

Equalities are eliminated, x = x0 + N y.  Phase I maximises t with F_b - t I >= 0 (within a trust bound),
phase II follows the central path of  c^T y / mu - sum_b log det F_b(y).  At the end X_b = mu F_b^{-1} is an
(approximate) dual certificate; we report the dual residual and the barrier gap mu * sum_b n_b."""
import numpy as np, time
from scipy.linalg.blas import dsyrk


def _syrk(Bm, H):
    # H += Bm Bm^T (upper triangle accumulated, symmetrised at the end of newton_parts)
    H += dsyrk(1.0, Bm, lower=0)


class LMI:
    @staticmethod
    def nullspace(E, e):
        U, s, Vt = np.linalg.svd(E, full_matrices=True)
        rank = int(np.sum(s > 1e-10 * s.max()))
        x0 = Vt[:rank].T @ ((U[:, :rank].T @ e) / s[:rank])
        assert np.abs(E @ x0 - e).max() < 1e-8
        return x0, Vt[rank:].T

    def __init__(self, blocks, E, e, c, verbose=True, x0N=None):
        """blocks: list (or generator) of (r, rows) with rows (r(r+1)/2, nx) = upper-triangle entries."""
        t0 = time.time()
        x0, N = self.nullspace(E, e) if x0N is None else x0N
        self.x0, self.N, self.f = x0, N, N.shape[1]
        self.c = N.T @ c
        self.c0 = c @ x0
        self.B = []   # per block: (r, F0 (r,r), Asv (svec, f) upper-triangle coefficients)
        def gen():
            if isinstance(blocks, list):
                while blocks:
                    yield blocks.pop(0)
            else:
                yield from blocks
        for r, rows in gen():
            iu = np.triu_indices(r)
            v0 = rows @ x0
            vN = np.ascontiguousarray(rows @ N)           # (svec, f)
            del rows
            F0 = np.zeros((r, r)); F0[iu] = v0; F0 = F0 + F0.T - np.diag(np.diag(F0))
            self.B.append((r, F0, vN))
        self.verbose = verbose
        if verbose:
            print('  LMI: %d free variables, %d blocks (max %d), setup %.1fs' % (
                self.f, len(self.B), max(b[0] for b in self.B), time.time() - t0), flush=True)

    def F(self, y, b):
        r, F0, Asv = b
        iu = np.triu_indices(r)
        M = np.zeros((r, r)); M[iu] = Asv @ y
        return F0 + M + M.T - np.diag(np.diag(M))

    def full(self, b):
        r, F0, Asv = b
        iu = np.triu_indices(r)
        A = np.zeros((self.f, r, r)); A[:, iu[0], iu[1]] = Asv.T
        A = A + A.transpose(0, 2, 1); A[:, np.arange(r), np.arange(r)] /= 2
        return A

    def mineig(self, y):
        return min(np.linalg.eigvalsh(self.F(y, b)).min() for b in self.B)

    def newton_parts(self, y, shift=0.0):
        """gradient of -sum log det(F_b - shift I) and Hessian; also returns logdet sum and inverses."""
        f = self.f
        g = np.zeros(f); H = np.zeros((f, f)); ld = 0.0; invs = []
        gt = 0.0; Ht = np.zeros(f); htt = 0.0
        for b in self.B:
            r = b[0]
            A = self.full(b)
            Fm = self.F(y, b) - shift * np.eye(r)
            L = np.linalg.cholesky(Fm)
            ld += 2 * np.log(np.diag(L)).sum()
            Li = np.linalg.inv(L)
            Fi = Li.T @ Li
            invs.append(Fi)
            Bm = np.einsum('ab,ibc,dc->iad', Li, A, Li, optimize=True).reshape(f, -1)
            g -= Bm @ np.eye(r).ravel()
            _syrk(Bm, H)
            # derivatives w.r.t. shift t (F - tI): d/dt(-logdet) = +Tr Fi
            Lv = (Li @ Li.T).ravel()      # Li Li^T, vec of L^-1 L^-T
            gt += np.trace(Fi)
            Ht -= Bm @ Lv                 # mixed: -Tr(Fi A_i Fi)
            htt += np.sum(Fi * Fi)
        H = np.triu(H) + np.triu(H, 1).T
        return g, H, ld, invs, gt, Ht, htt

    def phase1(self, y, maxit=200, R=1e4):
        """maximise t subject to F(y) - tI >= 0 and |y|^2 <= R^2 via barrier on (y, t)."""
        t = self.mineig(y) - 1.0
        mu = 1.0
        for it in range(maxit):
            if t > 1e-6 * 0 and self.mineig(y) > 0:
                break
            # objective: -t/mu - sum logdet(F - tI) - log(R^2 - |y|^2)
            g, H, ld, invs, gt, Ht, htt = self.newton_parts(y, t)
            q = R * R - y @ y
            g = g + 2 * y / q
            H = H + 2 * np.eye(self.f) / q + 4 * np.outer(y, y) / q ** 2
            gT = -1.0 / mu + gt
            Hfull = np.zeros((self.f + 1, self.f + 1))
            Hfull[:self.f, :self.f] = H; Hfull[:self.f, -1] = Ht; Hfull[-1, :self.f] = Ht; Hfull[-1, -1] = htt
            grad = np.concatenate([g, [gT]])
            d = -np.linalg.solve(Hfull + 1e-12 * np.eye(self.f + 1), grad)
            lam = np.sqrt(max(-grad @ d, 0))
            step = 1.0 if lam < 0.25 else 1.0 / (1 + lam)
            y = y + step * d[:-1]; t = t + step * d[-1]
            if lam < 0.5:
                mu /= 3
            if self.verbose and it % 10 == 0:
                print('    phase1 it %d t %.3e mineig %.3e' % (it, t, self.mineig(y)), flush=True)
        assert self.mineig(y) > 0, 'phase I failed (infeasible?)'
        return y

    def solve(self, y=None, mu0=10.0, mu_min=1e-9, shrink=0.2, M=1e5, verbose=None):
        """big-M path following:  min c^T y + M s  s.t. F(y) + s I >= 0, s >= 0 (s -> 0 if feasible)."""
        verbose = self.verbose if verbose is None else verbose
        t0 = time.time()
        f = self.f
        y = np.zeros(f) if y is None else y
        s = max(0.0, -self.mineig(y)) + 1.0
        mu = mu0
        nsum = sum(b[0] for b in self.B) + 1
        def merit(y, s, mu):
            if s <= 0:
                return np.inf
            v = (self.c @ y + M * s) / mu - np.log(s)
            for b in self.B:
                try:
                    L = np.linalg.cholesky(self.F(y, b) + s * np.eye(b[0]))
                except np.linalg.LinAlgError:
                    return np.inf
                v -= 2 * np.log(np.diag(L)).sum()
            return v
        while True:
            for it in range(60):
                g, H, ld, invs, gt, Ht, htt = self.newton_parts(y, -s)
                gs = -gt - 1.0 / s + M / mu
                Hs = htt + 1.0 / s ** 2
                Hys = -Ht
                Hf = np.zeros((f + 1, f + 1))
                Hf[:f, :f] = H; Hf[:f, f] = Hys; Hf[f, :f] = Hys; Hf[f, f] = Hs
                grad = np.concatenate([self.c / mu + g, [gs]])
                reg = 1e-13 * np.trace(Hf) / (f + 1)
                d = -np.linalg.solve(Hf + reg * np.eye(f + 1), grad)
                lam2 = -grad @ d
                if lam2 < 1e-9:
                    break
                st = 1.0 if lam2 < 0.1 else 1.0 / (1 + np.sqrt(lam2))
                m0 = merit(y, s, mu)
                while merit(y + st * d[:f], s + st * d[f], mu) > m0 - 0.25 * st * lam2 and st > 1e-8:
                    st *= 0.5
                y = y + st * d[:f]; s = s + st * d[f]
                if verbose and f > 1000:
                    print('      it %d lam2 %.2e step %.2f s %.2e obj %.6e (%.0fs)' % (it, lam2, st, s, self.c0 + self.c @ y, time.time() - t0), flush=True)
                if lam2 < 1e-4:
                    break
            val = self.c0 + self.c @ y
            res = self.c.copy()
            trX = 0.0
            for b, Fi in zip(self.B, invs):
                r = b[0]
                iu = np.triu_indices(r)
                Fs = (2 * Fi - np.diag(np.diag(Fi)))[iu]     # <A_i, Fi> via upper triangle
                res -= mu * (b[2].T @ Fs)
                trX += mu * np.trace(Fi)
            if verbose:
                print('    mu %.1e  obj %.8e  s %.2e  gap %.2e  dual-res %.1e  trX %.3f (%d its, %.0fs)' % (
                    mu, val, s, mu * nsum, np.abs(res).max(), trX, it + 1, time.time() - t0), flush=True)
            if mu < mu_min:
                break
            mu *= shrink
        self.y, self.s = y, s
        lb = val + M * s - mu * nsum
        return val, lb, y


def _unpack(v, r):
    iu = np.triu_indices(r)
    M = np.zeros((r, r)); M[iu] = v
    return M + M.T - np.diag(np.diag(M))


def _wvec(W):
    """weights such that <A_i, W> = Asv_i . _wvec(W) for symmetric A_i given by its upper triangle"""
    r = W.shape[0]
    iu = np.triu_indices(r)
    return (2 * W - np.diag(np.diag(W)))[iu]


def pdsolve(P, maxit=80, tol=1e-8, verbose=True):
    """Infeasible-start primal-dual path following (HKM direction, Mehrotra predictor-corrector) for
         min c^T y  s.t.  S = F0 + sum_i y_i A_i >= 0        (dual: max -<F0,X>, A(X) = c, X >= 0)."""
    t0 = time.time()
    f = P.f
    B = P.B
    y = np.zeros(f)
    Xs = [np.eye(b[0]) for b in B]
    Ss = [np.eye(b[0]) * max(1.0, 1 - np.linalg.eigvalsh(b[1]).min()) for b in B]
    nsum = sum(b[0] for b in B)
    Aop = lambda Ws: sum(b[2].T @ _wvec(W) for b, W in zip(B, Ws))
    Astar = lambda dy: [_unpack(b[2] @ dy, b[0]) for b in B]
    c = P.c
    for it in range(maxit):
        Fy = [b[1] + _unpack(b[2] @ y, b[0]) for b in B]
        rS = [F - S for F, S in zip(Fy, Ss)]
        rc = c - Aop(Xs)
        mu = sum(np.sum(X * S) for X, S in zip(Xs, Ss)) / nsum
        pobj = P.c0 + c @ y
        dobj = P.c0 - sum(np.sum(b[1] * X) for b, X in zip(B, Xs))
        pinf = max(np.abs(r).max() for r in rS); dinf = np.abs(rc).max()
        if verbose:
            print('    pd it %2d  pobj %+.8e  dobj %+.8e  mu %.1e  pinf %.1e  dinf %.1e  (%.0fs)' % (
                it, pobj, dobj, mu, pinf, dinf, time.time() - t0), flush=True)
        if mu < tol and pinf < tol and dinf < tol:
            break
        if pobj < -1e3 and it > 8:
            print('    diverging: relaxation unbounded / certificate infeasible', flush=True)
            break
        # Schur complement M = sum_b Bv Bv^T, Bv_j = P_b^T A_j R_b  (X = P P^T, S^-1 = R R^T)
        M = np.zeros((f, f))
        Sinv = []
        for b, X, S in zip(B, Xs, Ss):
            r = b[0]
            Lx = np.linalg.cholesky(X)
            Si = np.linalg.inv(S); Si = 0.5 * (Si + Si.T)
            Sinv.append(Si)
            Rs = np.linalg.cholesky(Si)
            A = P.full(b)
            Bv = np.einsum('ab,ibc,cd->iad', Lx.T, A, Rs, optimize=True).reshape(f, -1)
            M += dsyrk(1.0, Bv, lower=0)
        M = np.triu(M) + np.triu(M, 1).T
        Mc = np.linalg.cholesky(M + 1e-14 * np.trace(M) / f * np.eye(f))
        solveM = lambda v: np.linalg.solve(Mc.T, np.linalg.solve(Mc, v))

        def direction(sigma_mu, corr=None):
            # rhs: A(sigma mu S^-1) - A(X rS S^-1) - c   (+ corrector: -A(dXa dSa S^-1))
            Ts = []
            for X, S, Si, r_ in zip(Xs, Ss, Sinv, rS):
                T = sigma_mu * Si - X @ r_ @ Si
                Ts.append(T)
            if corr is not None:
                Ts = [T - Ca @ Si for T, Ca, Si in zip(Ts, corr, Sinv)]
            rhs = Aop([0.5 * (T + T.T) for T in Ts]) - c
            dy = solveM(rhs)
            dS = [a + r_ for a, r_ in zip(Astar(dy), rS)]
            dX = []
            for X, S, Si, d in zip(Xs, Ss, Sinv, dS):
                G = sigma_mu * Si - X - X @ d @ Si
                if corr is not None:
                    pass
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
        # predictor
        dy, dX, dS = direction(0.0)
        ap = min(1.0, 0.98 * maxstep(Xs, dX)); ad = min(1.0, 0.98 * maxstep(Ss, dS))
        mu_aff = sum(np.sum((X + ap * dx) * (S + ad * ds)) for X, dx, S, ds in zip(Xs, dX, Ss, dS)) / nsum
        sigma = min(1.0, (mu_aff / mu) ** 3)
        corr = [dx @ ds for dx, ds in zip(dX, dS)]
        dy, dX, dS = direction(sigma * mu, corr)
        ap = min(1.0, 0.95 * maxstep(Xs, dX)); ad = min(1.0, 0.95 * maxstep(Ss, dS))
        Xs = [X + ap * d for X, d in zip(Xs, dX)]
        y = y + ad * dy
        Ss = [S + ad * d for S, d in zip(Ss, dS)]
    P.y, P.Xs = y, Xs
    return pobj, dobj, y
