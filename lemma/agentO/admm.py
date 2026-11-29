"""ADMM for the replica relaxation built in relax.py, in G_f-reduced block coordinates.

Variable per family f: symmetric blocks Ytil_lam (m_lam x m_lam), embedded isometrically into full HS coordinates by
X_lam = B_lam Ytil_lam B_lam^T, where B_lam spans the G_f-invariant subspace of (x)_l S^{lam_l}.
Scaled form: xs_f = sqrt(d_f) x_f with d_f = sum over Gram entries using f of w^2, so that sum_c M_c^T M_c = I.

    x  <- Proj_A( sum_c M_c^T (z_c - u_c) - c/rho )
    z_c <- Proj_PSD( M_c x + u_c ) ;  u_c <- u_c + M_c x - z_c
Lower bound from the dual: lambda_c = -rho u_c (projected to PSD); see dual_bound().
"""
import itertools, time, sys, pickle
import numpy as np
import relax, rep

class Family:
    def __init__(self, R, fam):
        self.R = R; self.fam = fam
        L = R.L; r = R.r
        p_ = fam.count('a')
        grp = [s + tuple(p_ + x for x in t) for s in itertools.permutations(range(p_))
               for t in itertools.permutations(range(r - p_))]
        # block images of V_sigma per factor
        rho = []
        for l, f in enumerate(R.fac):
            n = R.ns[l]
            imgs = []
            for g in grp:
                V = rep.perm_op(n, g)
                imgs.append([H.T @ V @ H for (_, _, H) in f.blocks])
            rho.append(imgs)
        self.blk = [f.blockslices() for f in R.fac]
        self.lams = []
        self.B = {}
        for lam in itertools.product(*[range(len(b)) for b in self.blk]):
            ms = [self.blk[l][b][1] for l, b in enumerate(lam)]
            P = np.zeros((int(np.prod(ms)),) * 2)
            for gi in range(len(grp)):
                K = np.ones((1, 1))
                for l, b in enumerate(lam):
                    K = np.kron(K, rho[l][gi][b])
                P += K
            P /= len(grp)
            P = 0.5 * (P + P.T)
            ev, U = np.linalg.eigh(P)
            Bm = U[:, ev > 0.5]
            if Bm.shape[1] == 0:
                continue
            self.lams.append(lam)
            self.B[lam] = Bm
        self.size = sum(self.B[l].shape[1] ** 2 for l in self.lams)
        self.max_m = max(self.B[l].shape[1] for l in self.lams)

    def _sl(self, lam):
        return tuple(slice(self.blk[l][b][0], self.blk[l][b][0] + self.blk[l][b][1] ** 2) for l, b in enumerate(lam))

    def _ms(self, lam):
        return [self.blk[l][b][1] for l, b in enumerate(lam)]

    def embed(self, Y):
        T = np.zeros(self.R.shape)
        for lam in self.lams:
            ms = self._ms(lam); L = len(ms); P = int(np.prod(ms))
            Xl = self.B[lam] @ Y[lam] @ self.B[lam].T
            inv_axes = np.argsort([2 * l for l in range(L)] + [2 * l + 1 for l in range(L)])
            T[self._sl(lam)] = Xl.reshape(ms + ms).transpose(inv_axes).reshape([m * m for m in ms])
        return T

    def extract(self, T):
        Y = {}
        for lam in self.lams:
            ms = self._ms(lam); L = len(ms); P = int(np.prod(ms))
            axes = [2 * l for l in range(L)] + [2 * l + 1 for l in range(L)]
            Xl = T[self._sl(lam)].reshape([x for m in ms for x in (m, m)]).transpose(axes).reshape(P, P)
            Yl = self.B[lam].T @ Xl @ self.B[lam]
            Y[lam] = 0.5 * (Yl + Yl.T)
        return Y

def ydot(Y1, Y2):
    return sum(np.sum(Y1[k] * Y2[k]) for k in Y1)

def yadd(Y1, Y2, a=1.0):
    return {k: Y1[k] + a * Y2[k] for k in Y1}

def yscale(Y, a):
    return {k: a * Y[k] for k in Y}

def yzero(Y):
    return {k: np.zeros_like(v) for k, v in Y.items()}

class Solver:
    def __init__(self, R, verbose=True):
        self.R = R
        t0 = time.time()
        self.F = {f: Family(R, f) for f in R.fams}
        if verbose:
            for f in R.fams:
                print(f"  family {f}: reduced size {self.F[f].size}, max block {self.F[f].max_m}", flush=True)
        # usage weights
        d = {f: 0.0 for f in R.fams}
        for g in R.gram:
            for (i, j, fam, mats, w) in g['entries']:
                d[fam] += w * w
        self.d = d
        for f in R.fams:
            assert d[f] > 0, f"family {f} unused"
        # equality constraints in reduced coords: list of (list of (fam, mats, coef)), rhs scalar-or-0
        # marginals: for each 3-string g, all (fam, s) traces equal
        groups = {}
        for kind, fam, mats, g in R.eqs:
            if kind == 'marg':
                groups.setdefault(g, []).append((fam, mats))
        self.eqs = []
        for g, lst in groups.items():
            f0, m0 = lst[0]
            for (f1, m1) in lst[1:]:
                self.eqs.append([(f0, m0, 1.0), (f1, m1, -1.0)])
        for kind, fam, mats, g in R.eqs:
            if kind == 'stief':
                self.eqs.append([(fam, mats, 1.0)])
        if verbose:
            print(f"  built solver in {time.time()-t0:.1f}s; {len(self.eqs)} equality groups", flush=True)

    # ---- scaled variable helpers: xs[f] = sqrt(d_f) * Y_f
    def full(self, xs):
        return {f: self.F[f].embed(yscale(xs[f], 1 / np.sqrt(self.d[f]))) for f in self.R.fams}

    def E(self, xs, X=None):
        if X is None:
            X = self.full(xs)
        out = []
        for eq in self.eqs:
            v = None
            for (f, mats, c) in eq:
                term = c * relax.apply_kron(mats, X[f])
                v = term if v is None else v + term
            out.append(v)
        # normalisation
        out.append(np.array([np.sum(self.R.tauvec * X[self.R.obj_fam])]))
        return out

    def ET(self, lam):
        T = {f: np.zeros(self.R.shape) for f in self.R.fams}
        for eq, v in zip(self.eqs, lam[:-1]):
            for (f, mats, c) in eq:
                T[f] += c * relax.apply_kron([M.T for M in mats], v)
        T[self.R.obj_fam] += lam[-1][0] * self.R.tauvec
        return {f: yscale(self.F[f].extract(T[f]), 1 / np.sqrt(self.d[f])) for f in self.R.fams}

    def proj_affine(self, xs, tol=1e-10, maxit=200, warm=None):
        """Orthogonal projection onto {E x = e}, e = (0,...,0,1)."""
        res = self.E(xs)
        res[-1] = res[-1] - 1.0
        # solve (E E^T) lam = res by CG
        def EET(l):
            return self.E(self.ET(l))
        def dot(a, b):
            return sum(np.sum(x * y) for x, y in zip(a, b))
        lam = [np.zeros_like(v) for v in res] if warm is None else warm
        rr = [v - w for v, w in zip(res, EET(lam))] if warm is not None else [v.copy() for v in res]
        p = [v.copy() for v in rr]
        rs = dot(rr, rr); r0 = np.sqrt(dot(res, res)) + 1e-300
        it = 0
        while np.sqrt(rs) > tol * max(r0, 1e-12) and it < maxit and rs > 1e-30:
            Ap = EET(p)
            alpha = rs / dot(p, Ap)
            lam = [a + alpha * b for a, b in zip(lam, p)]
            rr = [a - alpha * b for a, b in zip(rr, Ap)]
            rsn = dot(rr, rr)
            p = [a + (rsn / rs) * b for a, b in zip(rr, p)]
            rs = rsn; it += 1
        corr = self.ET(lam)
        return {f: yadd(xs[f], corr[f], -1.0) for f in self.R.fams}, lam, it

    def cvec_red(self):
        c = {f: None for f in self.R.fams}
        for f in self.R.fams:
            T = self.R.cvec if f == self.R.obj_fam else np.zeros(self.R.shape)
            c[f] = yscale(self.F[f].extract(T), 1 / np.sqrt(self.d[f]))
        return c

    def M(self, X):
        return [self.R.gram_forward(g, X) for g in self.R.gram]

    def MT(self, Zs):
        T = {f: np.zeros(self.R.shape) for f in self.R.fams}
        for g, Ys in zip(self.R.gram, Zs):
            self.R.gram_adjoint(g, Ys, T)
        return {f: yscale(self.F[f].extract(T[f]), 1 / np.sqrt(self.d[f])) for f in self.R.fams}

    def solve(self, rho=1.0, iters=500, log_every=10, tol=1e-6, state=None, save=None, alpha=1.6, adapt=25):
        R = self.R
        c = self.cvec_red()
        if state is None:
            xs = {f: yzero(self.F[f].extract(np.zeros(R.shape))) for f in R.fams}
            X = self.full(xs)
            z = self.M(X)
            u = [[np.zeros_like(y) for y in zl] for zl in z]
        else:
            xs, z, u = state
        lamw = None
        t0 = time.time()
        hist = []
        for it in range(iters):
            w = [[zz - uu for zz, uu in zip(zl, ul)] for zl, ul in zip(z, u)]
            v = self.MT(w)
            v = {f: yadd(v[f], c[f], -1.0 / rho) for f in R.fams}
            xs, lamw, cgit = self.proj_affine(v, warm=lamw)
            X = self.full(xs)
            Mx = self.M(X)
            rp = 0.0; rd = 0.0; mins = []
            znew = []
            Mh = [[alpha * a + (1 - alpha) * b for a, b in zip(Mx[gi], z[gi])] for gi in range(len(R.gram))]
            for gi, g in enumerate(R.gram):
                vv = [a + b for a, b in zip(Mh[gi], u[gi])]
                mn = R.gram_project(g, vv)
                mins.append(mn)
                znew.append(vv)
            for gi in range(len(R.gram)):
                for e in range(len(z[gi])):
                    rd += np.sum((znew[gi][e] - z[gi][e]) ** 2)
                    u[gi][e] += Mh[gi][e] - znew[gi][e]
                    rp += np.sum((Mx[gi][e] - znew[gi][e]) ** 2)
            z = znew
            obj = R.objective(X)
            hist.append((it, obj, np.sqrt(rp), rho * np.sqrt(rd)))
            if it % log_every == 0 or it == iters - 1:
                print(f"it {it:5d} obj {obj:+.6e} rprim {np.sqrt(rp):.2e} rdual {rho*np.sqrt(rd):.2e} cg {cgit} "
                      f"t {time.time()-t0:.0f}s", flush=True)
            if np.sqrt(rp) < tol and rho * np.sqrt(rd) < tol:
                print(f"converged it {it} obj {obj:+.8e}")
                break
            # simple rho adaptation
            if it % adapt == adapt - 1:
                if np.sqrt(rp) > 5 * rho * np.sqrt(rd):
                    rho *= 2; u = [[x / 2 for x in ul] for ul in u]
                    print("  rho ->", rho)
                elif rho * np.sqrt(rd) > 5 * np.sqrt(rp):
                    rho /= 2; u = [[x * 2 for x in ul] for ul in u]
                    print("  rho ->", rho)
        self.state = (xs, z, u); self.rho = rho
        if save:
            with open(save, 'wb') as fh:
                pickle.dump(dict(xs=xs, z=z, u=u, rho=rho, hist=hist), fh)
        return obj, X

    def dual_bound(self):
        """Lower bound from lambda = -rho u, projected onto PSD; returns (bound, residual norm)."""
        xs, z, u = self.state
        R = self.R
        lam = []
        for g, ul in zip(R.gram, u):
            vv = [-self.rho * x for x in ul]
            R.gram_project(g, vv)
            lam.append(vv)
        c = self.cvec_red()
        mt = self.MT(lam)
        resid = {f: yadd(c[f], mt[f], -1.0) for f in R.fams}
        # remove the component in range(E^T): project resid onto the affine directions' orthogonal complement
        # tangent component = resid - ET(lam_e) with (E E^T) lam_e = E resid
        proj, lame, _ = self.proj_affine_lin(resid)
        tang = proj  # component of resid in null(E)
        tn = np.sqrt(sum(ydot(tang[f], tang[f]) for f in R.fams))
        # value: for x in A, (c - M^T lam) . x = (ET lame) . x = lame . E x = lame[-1] (normalisation)
        return float(lame[-1][0]), tn

    def proj_affine_lin(self, xs, tol=1e-12, maxit=500):
        res = self.E(xs)
        def EET(l):
            return self.E(self.ET(l))
        def dot(a, b):
            return sum(np.sum(x * y) for x, y in zip(a, b))
        lam = [np.zeros_like(v) for v in res]
        rr = [v.copy() for v in res]; p = [v.copy() for v in rr]
        rs = dot(rr, rr); r0 = np.sqrt(rs) + 1e-300; it = 0
        while np.sqrt(rs) > tol * r0 and it < maxit:
            Ap = EET(p); alpha = rs / dot(p, Ap)
            lam = [a + alpha * b for a, b in zip(lam, p)]
            rr = [a - alpha * b for a, b in zip(rr, Ap)]
            rsn = dot(rr, rr); p = [a + (rsn / rs) * b for a, b in zip(rr, p)]
            rs = rsn; it += 1
        corr = self.ET(lam)
        return {f: yadd(xs[f], corr[f], -1.0) for f in self.R.fams}, lam, it

def tomar_classes(r=4):
    """Tomar's first relaxation (k=3 certificate set): X31, X22, X13 with PT cuts and the two coupled blocks.
    His strings Y31=aaab, Y22=aabb, Y13=bbba; cuts are 1-based in the paper."""
    cl = []
    for T in [(), (3,), (0,), (0, 1)]:
        cl.append((T, ['aaab']))
        cl.append((T, ['bbba']))
    for T in [(), (0,), (2,), (0, 1), (0, 2)]:
        cl.append((T, ['aabb']))
    cl.append(((3,), ['aaba', 'bbab']))
    cl.append(((2, 3), ['aaab', 'abbb']))
    return cl

if __name__ == "__main__":
    k = int(sys.argv[1]); mode = sys.argv[2]; t = float(sys.argv[3]); iters = int(sys.argv[4])
    d = 3
    ns = tuple(int(x) for x in sys.argv[5].split(',')) + (2,) if len(sys.argv) > 5 else (d,) * k + (2,)
    if mode == 'tomar':
        gcs = tomar_classes(); fams = ['aaab', 'aabb', 'abbb']
    elif mode == 'tomar1':  # without second coupled block
        gcs = tomar_classes()[:-1]; fams = ['aaab', 'aabb', 'abbb']
    elif mode == 'full':
        gcs = relax.all_gram_classes(4, [(), (3,), (2, 3)]); fams = None
    else:
        raise SystemExit(mode)
    t0 = time.time()
    R = relax.Relaxation(ns, 4, families=fams, gram_classes=gcs, t=t)
    print('relaxation built', time.time() - t0, 'shape', R.shape, flush=True)
    S = Solver(R)
    obj, X = S.solve(rho=1.0, iters=iters, log_every=20)
    lb, tn = S.dual_bound()
    print(f"FINAL primal obj {obj:+.6e}  dual bound {lb:+.6e} (tangent residual {tn:.2e})")
