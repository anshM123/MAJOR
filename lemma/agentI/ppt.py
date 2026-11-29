"""Agent I: four-replica certificate (zzzb block, sorted lambdas given) with PPT constraints on single sites,
solved by ADMM in symmetry-adapted coordinates.

Certificate: Ytilde_lam on the full multiplicity space (x)_s C^{m_lam_s}, invariant under H = Stab(lam) x S3(rep)
(WLOG by averaging: the identity, PSD and PT-on-every-site are all H x S_n invariant).  Coordinates Yhat_k =
sqrt(d_k) Y_k per isotypic component k.  Constraints:
   c.x0 - t = <Yhat, A(x0)>,  N^T c = N^T A^*(Yhat)       (identity modulo relations [and isotropy])
   Yhat_k >= 0 ;   Gamma_s(Ytilde) >= 0 for the PT sites s (H'-blocks, H' = Stab cap Fix(s) x S3)
maximise t.   ADMM (scaled, over-relaxed, adaptive rho); dual moment vector x = x0 + rho N nu.
"""
import sys, os, time, pickle, itertools
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/MAJOR/lemma/agentG')
import numpy as np
from math import prod
import sym

HERE = os.path.dirname(os.path.abspath(__file__))


def svec_scale(m):
    iu = np.triu_indices(m)
    return iu, np.where(iu[0] == iu[1], 1.0, np.sqrt(2.0))


class LamData:
    def __init__(self, lam, ptmode):
        self.lam = lam; self.n = len(lam)
        self.K1 = sym.IsoBasis(lam, sym.groups_of(lam))
        self.N = self.K1.N; self.ms = self.K1.ms
        groups = sym.groups_of(lam)
        sites = [G[0] for G in groups]
        if ptmode == 'none':
            sites = []
        elif ptmode.startswith('j'):
            sites = [s for s in sites if str(lam[s]) in ptmode[1:]]
        elif ptmode.startswith('s'):            # explicit sites, e.g. s3
            sites = [int(c) for c in ptmode[1:]]
        self.sites = [s for s in sites if self.ms[s] > 1]
        self.K2 = {s: sym.IsoBasis(lam, sym.groups_of(lam, fixed=(s,))) for s in self.sites}
        for B in [self.K1] + list(self.K2.values()):
            for k in B.kappas:
                k['Uf'] = np.ascontiguousarray(k['U'].reshape(self.N, -1)) / k['d'] ** 0.25

    @staticmethod
    def embed(B, Ys):
        N = B.N
        X = np.zeros((N, N))
        for k, Y in zip(B.kappas, Ys):
            d, m, Uf = k['d'], k['m'], k['Uf']
            W = (Uf.reshape(N, d, m) @ Y).reshape(N, d * m)
            X += W @ Uf.T
        return X

    @staticmethod
    def compress(B, X):
        out = []
        N = B.N
        for k in B.kappas:
            d, m, Uf = k['d'], k['m'], k['Uf']
            XU = (X @ Uf).reshape(N, d, m)
            Y = np.einsum('nam,nak->mk', Uf.reshape(N, d, m), XU, optimize=True)
            out.append(0.5 * (Y + Y.T))
        return out

    def pt(self, X, s):
        n = self.n
        T = X.reshape(self.ms + self.ms)
        ax = list(range(2 * n)); ax[s], ax[n + s] = ax[n + s], ax[s]
        return np.ascontiguousarray(T.transpose(ax)).reshape(self.N, self.N)

    def gam(self, Ys):
        X = self.embed(self.K1, Ys)
        return {s: self.compress(self.K2[s], self.pt(X, s)) for s in self.sites}

    def gamT(self, Zs):
        X = None
        for s, Z in Zs.items():
            P = self.pt(self.embed(self.K2[s], Z), s)
            X = P if X is None else X + P
        return self.compress(self.K1, X)


def psd_proj(Y):
    w, V = np.linalg.eigh(Y)
    wp = np.maximum(w, 0)
    return (V * wp) @ V.T, w.min()


class Problem:
    def __init__(self, n, lams, obj='Qp', iso=False, ptmode='all', verbose=True, fixt=None):
        import rep4
        R = rep4.Relax4(n, btypes=(), verbose=False)
        self.R = R
        nx = R.norb
        E = [np.eye(nx)[[R.norm]], R.Rel]; e = [np.ones(1), np.zeros(R.Rel.shape[0])]
        if iso:
            zi = np.where(R.zero)[0]; Z = np.zeros((len(zi), nx)); Z[np.arange(len(zi)), zi] = 1
            E.append(Z); e.append(np.zeros(len(zi)))
        E = np.vstack(E); e = np.concatenate(e)
        U, s, Vt = np.linalg.svd(E, full_matrices=True)
        rank = int(np.sum(s > 1e-10 * s.max()))
        x0 = Vt[:rank].T @ ((U[:, :rank].T @ e) / s[:rank])
        Nn = Vt[rank:].T
        self.x0, self.Nn = x0, Nn
        c = R.objm if obj == 'Qm' else R.objp
        self.c = c
        self.beta = Nn.T @ c
        self.L = []
        Acols, gs = [], []
        self.tidx = []     # (lam index, kappa index, slice into stacked svec)
        off = 0
        t0 = time.time()
        for li, lam in enumerate(lams):
            Ld = LamData(lam, ptmode)
            rows = pickle.load(open(os.path.join(HERE, 'rows_n%d_%s.pkl' % (n, ''.join(map(str, lam)))), 'rb'))
            rd = {lab: (r, rw) for lab, r, rw in rows}
            for ki, k in enumerate(Ld.K1.kappas):
                if not k['triv']:
                    continue
                r, rw = rd[k['label']]
                assert r == k['m']
                iu, sc = svec_scale(r)
                Bk = np.sqrt(k['d']) * sc[:, None] * rw          # svec(<.,sqrt d G1(x)>) rows
                Acols.append(Bk @ Nn); gs.append(Bk @ x0)
                self.tidx.append((li, ki, slice(off, off + len(sc))))
                off += len(sc)
            self.L.append(Ld)
        self.A = np.ascontiguousarray(np.vstack(Acols).T)     # (f, Dt)
        self.g = np.concatenate(gs)
        self.Dt = off
        self.fixt = fixt
        if fixt is not None:      # feasibility at fixed t: add the row g.Y = c.x0 - t, objective 0
            self.A = np.vstack([self.A, self.g[None, :]])
            self.beta = np.concatenate([self.beta, [self.c @ self.x0 - fixt]])
            self.g = np.zeros_like(self.g)
        self.wt = np.concatenate([np.full(sl.stop - sl.start, 1.0 + len(self.L[li].sites)) for li, ki, sl in self.tidx])
        M = (self.A / self.wt) @ self.A.T
        w, V = np.linalg.eigh(M)
        keep = w > 1e-10 * w.max()
        self.Minv = (V[:, keep] / w[keep]) @ V[:, keep].T
        resid = self.beta - self.A @ (self.A.T @ (self.Minv @ self.beta) / self.wt)
        if verbose:
            print('Problem n=%d obj=%s iso=%s pt=%s: f=%d, rank A=%d, Dt=%d, beta residual %.1e, setup %.0fs' % (
                n, obj, iso, ptmode, Nn.shape[1], keep.sum(), self.Dt, np.abs(resid).max(), time.time() - t0), flush=True)
            for Ld in self.L:
                print('   lam', Ld.lam, 'N', Ld.N, 'K1 blocks', [k['m'] for k in Ld.K1.kappas], 'PT sites', Ld.sites,
                      {s: [k['m'] for k in B.kappas] for s, B in Ld.K2.items()}, flush=True)

    # ---- svec of triv blocks ----
    def tri_vec(self, Ys):
        v = np.empty(self.Dt)
        for li, ki, sl in self.tidx:
            Y = Ys[li][ki]; iu, sc = svec_scale(Y.shape[0])
            v[sl] = Y[iu] * sc
        return v

    def tri_set(self, Ys, v):
        for li, ki, sl in self.tidx:
            m = Ys[li][ki].shape[0]; iu, sc = svec_scale(m)
            Y = np.zeros((m, m)); Y[iu] = v[sl] / sc
            Ys[li][ki] = Y + Y.T - np.diag(np.diag(Y))

    def tvalue(self, Ys):
        return self.c @ self.x0 - self.g @ self.tri_vec(Ys)

    def solve(self, rho=1.0, alpha=1.6, maxit=5000, tol=1e-7, verbose=50, warm=None, tlog=None):
        L = self.L
        Z1 = [[np.zeros((k['m'], k['m'])) for k in Ld.K1.kappas] for Ld in L]
        U1 = [[np.zeros_like(Z) for Z in Zl] for Zl in Z1]
        Z2 = [{s: [np.zeros((k['m'], k['m'])) for k in Ld.K2[s].kappas] for s in Ld.sites} for Ld in L]
        U2 = [{s: [np.zeros_like(Z) for Z in Zs] for s, Zs in z.items()} for z in Z2]
        if warm is not None:
            Z1, U1, Z2, U2, rho = warm
        t0 = time.time()
        hist = []
        for it in range(maxit):
            # ---- x-update ----
            Ys = []
            for li, Ld in enumerate(L):
                V = [Z - U for Z, U in zip(Z1[li], U1[li])]
                if Ld.sites:
                    W = Ld.gamT({s: [Z - U for Z, U in zip(Z2[li][s], U2[li][s])] for s in Ld.sites})
                    V = [a + b for a, b in zip(V, W)]
                Ys.append([v / (1.0 + len(Ld.sites)) for v in V])
            v0 = self.tri_vec(Ys) - (self.g / rho) / self.wt
            nu = self.Minv @ (self.A @ v0 - self.beta)
            v = v0 - (self.A.T @ nu) / self.wt
            self.tri_set(Ys, v)
            # ---- z-update ----
            r_p = 0.0; r_d = 0.0; mn1 = 0.0; mn2 = 0.0; nrm = 0.0
            for li, Ld in enumerate(L):
                for ki in range(len(Ys[li])):
                    Y = Ys[li][ki]
                    q = alpha * Y + (1 - alpha) * Z1[li][ki]
                    Zn, mn = psd_proj(q + U1[li][ki])
                    mn1 = min(mn1, np.linalg.eigvalsh(Y).min()) if it % verbose == 0 else mn1
                    U1[li][ki] += q - Zn
                    r_p += np.sum((Y - Zn) ** 2); r_d += np.sum((Zn - Z1[li][ki]) ** 2); nrm += np.sum(Y ** 2)
                    Z1[li][ki] = Zn
                if Ld.sites:
                    G = Ld.gam(Ys[li])
                    for s in Ld.sites:
                        for ki in range(len(G[s])):
                            Y = G[s][ki]
                            q = alpha * Y + (1 - alpha) * Z2[li][s][ki]
                            Zn, mn = psd_proj(q + U2[li][s][ki])
                            if it % verbose == 0:
                                mn2 = min(mn2, np.linalg.eigvalsh(Y).min())
                            U2[li][s][ki] += q - Zn
                            r_p += np.sum((Y - Zn) ** 2); r_d += np.sum((Zn - Z2[li][s][ki]) ** 2)
                            Z2[li][s][ki] = Zn
            r_p = np.sqrt(r_p); r_d = rho * np.sqrt(r_d)
            t = self.tvalue(Ys)
            xd = self.x0 + rho * self.Nn @ nu
            dval = self.c @ xd
            hist.append((it, t, dval, r_p, r_d))
            if verbose and it % verbose == 0:
                print('  it %5d  t %+.6e  dual %+.6e  r_p %.1e r_d %.1e  minY %.1e minPT %.1e  |Y| %.1e rho %.2g (%.0fs)' % (
                    it, t, dval, r_p, r_d, mn1, mn2, np.sqrt(nrm), rho, time.time() - t0), flush=True)
                if tlog:
                    pickle.dump((Z1, U1, Z2, U2, rho), open(tlog, 'wb'))
            if r_p < tol * max(1, np.sqrt(nrm)) and r_d < tol and abs(t - dval) < 10 * tol:
                break
            # adaptive rho
            if it % 25 == 0 and it > 0:
                if r_p > 10 * r_d:
                    f = 2.0
                elif r_d > 10 * r_p:
                    f = 0.5
                else:
                    f = 1.0
                if f != 1.0:
                    rho *= f
                    for li in range(len(L)):
                        U1[li] = [U / f for U in U1[li]]
                        U2[li] = {s: [U / f for U in Us] for s, Us in U2[li].items()}
        self.state = (Z1, U1, Z2, U2, rho)
        self.Ys = Ys
        return t, dval, hist


if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int); ap.add_argument('lams')
    ap.add_argument('--obj', default='Qp'); ap.add_argument('--iso', type=int, default=0)
    ap.add_argument('--pt', default='all'); ap.add_argument('--maxit', type=int, default=5000)
    ap.add_argument('--rho', type=float, default=1.0); ap.add_argument('--every', type=int, default=50)
    ap.add_argument('--tol', type=float, default=1e-7); ap.add_argument('--save', default=None)
    a = ap.parse_args()
    lams = [tuple(int(c) for c in s) for s in a.lams.split(',')]
    P = Problem(a.n, lams, a.obj, bool(a.iso), a.pt)
    t, d, h = P.solve(rho=a.rho, maxit=a.maxit, verbose=a.every, tol=a.tol, tlog=a.save)
    print('RESULT n=%d lams=%s obj=%s iso=%d pt=%s: t %.6e dual %.6e after %d its' % (
        a.n, a.lams, a.obj, a.iso, a.pt, t, d, len(h)), flush=True)
    if a.save:
        pickle.dump(P.state, open(a.save, 'wb'))
