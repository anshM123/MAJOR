"""Symmetry-reduced version of fosdp.FO for anchors with a monomial stabiliser
(site permutations sigma with sigma a ~ a, and a diagonal torus fixing a up to phase).
The SDP of Xiong Thm 2.3 is covariant under B -> (U (x) U) B (U (x) U)^*  (U local unitary with U a ~ a;
W commutes with U (x) U, Xiong Sec. 2.1), and (W - B)^tau then transforms with conj(U) (x) U.
So the optimum can be taken in the commutant; blocks are found numerically.
Real arithmetic is used throughout (requires a real anchor; complex conjugation is then a symmetry).
"""
import numpy as np, scipy.linalg as sl, itertools, time, sympy
from scipy.optimize import minimize
from ycore import *

d = 3

def word_list(k):
    return list(itertools.product(range(d), repeat=k))

def stabiliser(a, k, tol=1e-10):
    N = d**k; W = word_list(k)
    a = np.asarray(a, complex); a = a/np.linalg.norm(a)
    idx = {w: i for i, w in enumerate(W)}
    perms = []
    for s in itertools.permutations(range(k)):
        p = np.array([idx[tuple(w[s[r]] for r in range(k))] for w in W])
        b = a[p]
        ov = np.vdot(a, b)
        if abs(abs(ov) - 1) < tol:
            perms.append(p)
    # torus: theta_{r,l}, sum_r theta_{r,w_r} = phi on supp(a)
    supp = [W[i] for i in range(N) if abs(a[i]) > tol]
    rows = []
    for w in supp:
        row = [0]*(3*k + 1)
        for r in range(k): row[3*r + w[r]] += 1
        row[-1] = -1
        rows.append(row)
    ns = sympy.Matrix(rows).nullspace()
    ch = []
    for v in ns:
        v = sympy.Matrix(v); den = sympy.ilcm(*[x.q for x in v]); v = v*den
        th = np.array([int(x) for x in v[:-1]]).reshape(k, 3)
        c = np.array([sum(th[r, w[r]] for r in range(k)) for w in W])
        if np.ptp(c) > 0:
            ch.append(c)
    charges = np.array(ch).T if ch else np.zeros((N, 0), int)
    return perms, charges

class Rep:
    def __init__(self, N, perms, charges, sign, rng):
        n = N*N
        self.n = n
        self.pp = [(p[:, None]*N + p[None, :]).reshape(-1) for p in perms]   # (i,o) -> (p i, p o)
        if charges.shape[1]:
            beta = rng.normal(size=charges.shape[1])
            cw = charges @ beta
            key = (sign*cw[:, None] + cw[None, :]).reshape(-1)
        else:
            key = np.zeros(n)
        self.key = key
        self.mask = np.abs(key[:, None] - key[None, :]) < 1e-9
        # random hermitian element of the group algebra
        A = np.diag(key*1.0)
        al = rng.normal(size=len(self.pp))
        for c, q in zip(al, self.pp):
            Pm = np.zeros((n, n)); Pm[q, np.arange(n)] = 1
            A += c*(Pm + Pm.T)
        A = A + 0.37*np.diag(np.sin(3.1*key))
        w, V = np.linalg.eigh(A)
        # cluster eigenvalues
        cl = []; start = 0
        for i in range(1, n+1):
            if i == n or w[i] - w[i-1] > 1e-7:
                cl.append(V[:, start:i]); start = i
        R = self.twirl(rng.normal(size=(n, n)))
        R = R + R.T
        specs = [np.linalg.eigvalsh(Vc.T @ R @ Vc) for Vc in cl]
        groups = []
        for c, s in zip(cl, specs):
            for g in groups:
                if len(g['spec']) == len(s) and np.allclose(g['spec'], s, atol=1e-7):
                    g['d'] += 1; break
            else:
                groups.append(dict(V=c, spec=s, d=1))
        self.V = [g['V'] for g in groups]; self.dims = [g['d'] for g in groups]
        assert sum(V.shape[1]*dd for V, dd in zip(self.V, self.dims)) == n
        # check twirl reconstruction
        for V, dd in zip(self.V, self.dims):
            Y = rng.normal(size=(V.shape[1],)*2); Y = Y + Y.T
            Bf = dd*self.twirl(V @ Y @ V.T)
            assert np.abs(V.T @ Bf @ V - Y).max() < 1e-8, 'twirl reconstruction failed'

    def twirl(self, X):
        n = self.n
        T = np.zeros_like(X)
        for q in self.pp:
            T += X[np.ix_(q, q)]
        T /= len(self.pp)
        return np.where(self.mask, T, 0.0)

    def compress(self, X):
        return [V.T @ X @ V for V in self.V]

    def expand1(self, blocks):
        """sum_l d_l V_l X_l V_l^T (one copy each)."""
        return sum(dd*(V @ X @ V.T) for V, X, dd in zip(self.V, blocks, self.dims))

class SymFO:
    def __init__(self, S, a, mode='strong', seed=0, csh=10.0):
        a = np.real(np.asarray(a)); a = a/np.linalg.norm(a)
        self.S = S; self.N = N = S.N; self.a = a; self.mode = mode
        rng = np.random.default_rng(seed)
        perms, charges = stabiliser(a.astype(complex), S.k)
        self.nperm = len(perms); self.ntorus = charges.shape[1]
        t0 = time.time()
        self.r1 = Rep(N, perms, charges, +1, rng)
        self.r2 = Rep(N, perms, charges, -1, rng)
        self.setup_time = time.time() - t0
        W = S.W.real; H = S.H.real
        Pa = np.kron(np.outer(a, a), np.eye(N))
        self.W1 = self.r1.compress(W); self.Pa1 = self.r1.compress(Pa)
        self.Pp1 = [np.eye(len(P)) - P for P in self.Pa1]
        self.H = H; self.csh = csh
        o = anchor_objects(S, a.astype(complex))
        Q = o['Q'].real
        self.B0 = [Pp @ X @ Pp for Pp, X in zip(self.Pp1, self.r1.compress(W - Q))]
        self.nfev = 0

    def info(self):
        return 'perms=%d torus=%d  rep1 blocks %s  rep2 blocks %s  setup %.0fs' % (
            self.nperm, self.ntorus, [(V.shape[1], dd) for V, dd in zip(self.r1.V, self.r1.dims)][:12],
            [(V.shape[1], dd) for V, dd in zip(self.r2.V, self.r2.dims)][:12], self.setup_time)

    def fullB(self, Bl):
        return self.r1.twirl(self.r1.expand1(Bl))

    def blocks(self, Yl):
        Bl = [Pp @ Y @ Pp for Pp, Y in zip(self.Pp1, Yl)]
        out = [[B + self.csh*Pa for B, Pa in zip(Bl, self.Pa1)]]
        if self.mode == 'strong':
            out.append([2*W - B for W, B in zip(self.W1, Bl)])
        Bf = self.fullB(Bl)
        M3 = self.H - pt(Bf, self.N)
        out.append(self.r2.compress(M3))
        return out, Bl

    def margins(self, Yl):
        out, _ = self.blocks(Yl)
        return [min(np.linalg.eigvalsh(M)[0] for M in grp) for grp in out]

    def fg(self, Yl, beta):
        out, Bl = self.blocks(Yl)
        dims = [self.r1.dims]*(len(out)-1) + [self.r2.dims]
        eig = [[sl.eigh(M, driver='evr', check_finite=False) for M in grp] for grp in out]
        lmin = min(w[0] for grp in eig for w, V in grp)
        Z = sum(dd*np.exp(-beta*(w - lmin)).sum() for grp, ds in zip(eig, dims) for (w, V), dd in zip(grp, ds))
        f = lmin - np.log(Z)/beta
        Gs = [[(V*(np.exp(-beta*(w - lmin))/Z)) @ V.T for w, V in grp] for grp in eig]
        d1 = self.r1.dims
        GB = [dd*G for G, dd in zip(Gs[0], d1)]
        if self.mode == 'strong':
            GB = [g - dd*G for g, G, dd in zip(GB, Gs[1], d1)]
        T = pt(self.r2.expand1(Gs[-1]), self.N)
        Tc = self.r1.compress(self.r1.twirl(T))
        GB = [g - dd*t for g, t, dd in zip(GB, Tc, d1)]
        GY = [Pp @ g @ Pp for Pp, g in zip(self.Pp1, GB)]
        self.nfev += 1
        return f, GY, lmin

    def pack(self, Yl): return np.concatenate([Y.reshape(-1) for Y in Yl])
    def unpack(self, x):
        out = []; i = 0
        for V in self.r1.V:
            m = V.shape[1]; Y = x[i:i+m*m].reshape(m, m); out.append((Y + Y.T)/2); i += m*m
        return out

    def solve(self, Yl=None, betas=(100, 300, 1000, 3000), maxiter=300, verbose=True, tol_stop=None):
        Yl = self.B0 if Yl is None else Yl
        best = [-np.inf, Yl]
        for beta in betas:
            def fun(x):
                Y = self.unpack(x)
                f, GY, lmin = self.fg(Y, beta)
                if lmin > best[0]:
                    best[0] = lmin; best[1] = [y.copy() for y in Y]
                return -f, -self.pack(GY)
            t0 = time.time()
            r = minimize(fun, self.pack(best[1] if best[0] > -np.inf else Yl), jac=True, method='L-BFGS-B',
                         options=dict(maxiter=maxiter, maxcor=20, gtol=1e-12, ftol=1e-15))
            if verbose:
                print('   beta=%g it=%d f=%.6f best=%.6f margins=%s (%.0fs)' % (beta, r.nit, -r.fun, best[0],
                      np.round(self.margins(best[1]), 6), time.time()-t0), flush=True)
            if tol_stop is not None and best[0] > tol_stop: break
        return best[0], best[1]
