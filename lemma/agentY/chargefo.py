"""Charge-sector solver for anchors fixed (up to phase) by a diagonal local torus (sparse anchors).
Exact block structure: B commutes with D (x) D (rep1, key c(i)+c(o)); (W-B)^tau commutes with conj(D) (x) D
(rep2, key -c(i)+c(o)); tau is a bijection between the two block patterns, implemented by index maps.
Never forms N^2 x N^2 matrices, so k = 4 (N^2 = 6561) is cheap.  Real anchors, real arithmetic.
Measures: t3 (Xiong Def 2.2(b) with symmetric margins) or lowpen (lower-cap margin with penalised upper/J(K)).
"""
import numpy as np, scipy.linalg as sl, time
from scipy.optimize import minimize
from ycore import *
from symsdp import stabiliser

class ChargeFO:
    def __init__(self, S, a, charges=None, mode='strong', csh=10.0, lowpen=None):
        self.S = S; N = S.N; self.N = N; self.mode = mode; self.csh = csh; self.lowpen = lowpen
        a = np.real(a); a = a/np.linalg.norm(a); self.a = a
        if charges is None:
            _, charges = stabiliser(a.astype(complex), S.k)
        self.charges = charges
        c = charges.astype(np.int64)
        base = 4*S.k + 3
        def keyof(cc):   # integer key of integer charge vectors
            kk = np.zeros(cc.shape[0], np.int64)
            for j in range(cc.shape[1]): kk = kk*(4*base) + (cc[:, j] + 2*base)
            return kk
        I = np.repeat(np.arange(N), N); O = np.tile(np.arange(N), N)   # pair g = i*N+o
        k1 = keyof(c[I] + c[O]); k2 = keyof(-c[I] + c[O])
        self.sec1 = [np.nonzero(k1 == u)[0] for u in np.unique(k1)]
        self.sec2 = [np.nonzero(k2 == u)[0] for u in np.unique(k2)]
        # positions of pair g inside rep2 sectors
        sid2 = np.empty(N*N, np.int64); loc2 = np.empty(N*N, np.int64)
        for s, idx in enumerate(self.sec2): sid2[idx] = s; loc2[idx] = np.arange(len(idx))
        off2 = np.cumsum([0] + [len(x)**2 for x in self.sec2])
        self.off2 = off2
        # tau map: rep1 flat entries -> rep2 flat positions
        maps = []
        for idx in self.sec1:
            i, o = idx // N, idx % N
            R = (i[None, :]*N + o[:, None])      # row (j,o) for entry (a=(i_a,o_a), b=(j_b,p_b)) -> need careful
            # entry (a,b): row g_a=(i_a,o_a), col g_b=(j_b,p_b); image row (j_b,o_a), col (i_a,p_b)
            rows = (i[None, :]*0 + (idx % N)[:, None])  # placeholder (overwritten below)
            ia = i[:, None]; oa = o[:, None]; jb = i[None, :]; pb = o[None, :]
            rr = jb*N + oa; cc = ia*N + pb
            s2 = sid2[rr]; assert np.all(s2 == sid2[cc])
            pos = off2[s2] + loc2[rr]*np.array([len(self.sec2[s]) for s in range(len(self.sec2))])[s2] + loc2[cc]
            maps.append(pos.reshape(-1))
        self.tmap = np.concatenate(maps)
        assert len(np.unique(self.tmap)) == len(self.tmap) == off2[-1], 'tau map not bijective'
        W = S.W.real; Hm = S.H.real
        self.W1 = [W[np.ix_(x, x)] for x in self.sec1]
        self.H2 = [Hm[np.ix_(x, x)] for x in self.sec2]
        self.set_anchor(a)
        self.nfev = 0

    def set_anchor(self, a):
        N = self.N; a = np.real(a); a = a/np.linalg.norm(a); self.a = a
        self.Pa1 = []
        for x in self.sec1:
            i, o = x // N, x % N
            self.Pa1.append(np.outer(a[i], a[i])*(o[:, None] == o[None, :]))
        self.Pp1 = [np.eye(len(P)) - P for P in self.Pa1]
        o_ = anchor_objects(self.S, a.astype(complex)) if N <= 81 else None
        if o_ is not None:
            Q = o_['Q'].real
            self.B0 = [Pp @ (W - Q[np.ix_(x, x)]) @ Pp for Pp, W, x in zip(self.Pp1, self.W1, self.sec1)]
        else:
            self.B0 = self.raw_blocks()

    def raw_blocks(self):
        """Q_a blocks without forming N^2 x N^2: Q = (H A D^-1 A^* H)^tau with A = a (x) I (a real)."""
        N = self.N; a = self.a; k = self.S.k
        # H A : columns y -> H (a (x) e_y); H is a tensor product so apply site-wise
        h = site_choi()                       # (i,o),(j,o')
        T = np.einsum('j,yq->jqy', a, np.eye(N)).reshape([3]*k + [3]*k + [N])   # vector a(x)e_y indexed (j..., q..., y)
        # apply H = (x)_r h_r with input-first ordering: h acts on (i_r, o_r)
        h4 = h.reshape(3, 3, 3, 3)
        for r in range(k):
            T = np.moveaxis(np.tensordot(h4, T, axes=([2, 3], [r, k+r])), [0, 1], [r, k+r])
        HA = T.reshape(N*N, N)
        D = HA[:N*N].reshape(N, N, N)  # not used
        A = np.kron(a.reshape(N, 1), np.eye(N))
        Dm = A.T @ HA
        J = HA @ np.linalg.solve(Dm, HA.T)
        self._JPsi = J
        Q = pt(J, N)
        return [Pp @ (W - Q[np.ix_(x, x)]) @ Pp for Pp, W, x in zip(self.Pp1, self.W1, self.sec1)]

    def tau12(self, blocks1):
        flat = np.concatenate([b.reshape(-1) for b in blocks1])
        out = np.empty_like(flat); out[self.tmap] = flat
        return [out[self.off2[s]:self.off2[s+1]].reshape(len(x), len(x)) for s, x in enumerate(self.sec2)]

    def tau21(self, blocks2):
        flat = np.concatenate([b.reshape(-1) for b in blocks2])
        out = flat[self.tmap]
        res = []; i = 0
        for x in self.sec1:
            m = len(x); res.append(out[i:i+m*m].reshape(m, m)); i += m*m
        return res

    def blocks(self, Yl):
        Bl = [Pp @ Y @ Pp for Pp, Y in zip(self.Pp1, Yl)]
        out = [[B + self.csh*Pa for B, Pa in zip(Bl, self.Pa1)]]
        if self.mode == 'strong':
            out.append([2*W - B for W, B in zip(self.W1, Bl)])
        Bt = self.tau12(Bl)
        out.append([H - b for H, b in zip(self.H2, Bt)])
        return out, Bl

    def margins(self, Yl):
        out, _ = self.blocks(Yl)
        return [min(np.linalg.eigvalsh(M)[0] for M in grp if len(M)) for grp in out]

    def fg(self, Yl, beta):
        out, Bl = self.blocks(Yl)
        eig = [[sl.eigh(M, driver='evr', check_finite=False) for M in grp] for grp in out]
        if self.lowpen is None:
            lmin = min(w[0] for grp in eig for w, V in grp)
            Z = sum(np.exp(-beta*(w - lmin)).sum() for grp in eig for w, V in grp)
            f = lmin - np.log(Z)/beta
            Gs = [[(V*(np.exp(-beta*(w - lmin))/Z)) @ V.T for w, V in grp] for grp in eig]
        else:
            rho = self.lowpen; e2 = eig[1]
            lmin = min(w[0] for w, V in e2)
            Z = sum(np.exp(-beta*(w - lmin)).sum() for w, V in e2)
            f = lmin - np.log(Z)/beta
            G2 = [(V*(np.exp(-beta*(w - lmin))/Z)) @ V.T for w, V in e2]
            Gp = []
            for gi in (0, 2):
                gg = []
                for w, V in eig[gi]:
                    wn = np.minimum(w, 0.0); f -= rho*np.sum(wn**2); gg.append((V*(-2*rho*wn)) @ V.T)
                Gp.append(gg)
            Gs = [Gp[0], G2, Gp[1]]
            self.negs = (min(w[0] for w, V in eig[0]), min(w[0] for w, V in eig[2]))
        GB = list(Gs[0])
        if self.mode == 'strong':
            GB = [g - G for g, G in zip(GB, Gs[1])]
        T = self.tau21(Gs[-1])
        GB = [g - t for g, t in zip(GB, T)]
        GY = [Pp @ g @ Pp for Pp, g in zip(self.Pp1, GB)]
        self._GB = GB; self._G1 = Gs[0]
        self.nfev += 1
        return f, GY, lmin

    def grad_a(self, Yl):
        """envelope gradient wrt unit anchor (call after fg at the same Yl)."""
        N = self.N
        Fin = np.zeros((N, N))
        for x, g, Pp, Y, G1 in zip(self.sec1, self._GB, self.Pp1, Yl, self._G1):
            F = -(g @ Pp @ Y + Y @ Pp @ g) + self.csh*G1
            i, o = x // N, x % N
            msk = (o[:, None] == o[None, :])
            np.add.at(Fin, (np.repeat(i, len(x)).reshape(len(x), len(x))[msk], np.tile(i, len(x)).reshape(len(x), len(x))[msk]), F[msk])
        Fin = (Fin + Fin.T)/2
        ga = 2*Fin @ self.a
        return ga - (ga @ self.a)*self.a

    def pack(self, Yl): return np.concatenate([Y.reshape(-1) for Y in Yl])
    def unpack(self, x):
        out = []; i = 0
        for s in self.sec1:
            m = len(s); Y = x[i:i+m*m].reshape(m, m); out.append((Y + Y.T)/2); i += m*m
        return out

    def inner(self, Yl, beta, maxiter):
        best = [-np.inf, Yl]
        def fun(x):
            Y = self.unpack(x)
            f, GY, lmin = self.fg(Y, beta)
            if lmin > best[0]: best[0] = lmin; best[1] = [y.copy() for y in Y]
            return -f, -self.pack(GY)
        r = minimize(fun, self.pack(Yl), jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, maxcor=20, gtol=1e-12, ftol=1e-15))
        return best[0], best[1], self.unpack(r.x)

    def solve(self, Yl=None, betas=(100, 300, 1000, 3000), maxiter=300, verbose=True, tol_stop=None, log=print):
        Y = self.B0 if Yl is None else Yl
        tb = -np.inf
        for beta in betas:
            t0 = time.time()
            t, Yb, Y = self.inner(Y, beta, maxiter)
            if t > tb: tb, Ybest = t, Yb
            if verbose: log('   beta=%g best=%.6f margins=%s (%.0fs)' % (beta, tb, np.round(self.margins(Ybest), 6), time.time()-t0))
            if tol_stop is not None and tb > tol_stop: break
        return tb, Ybest

    def info(self):
        s1 = sorted(len(x) for x in self.sec1); s2 = sorted(len(x) for x in self.sec2)
        return 'torus dim %d; %d rep1 sectors (max %d), %d rep2 sectors (max %d)' % (self.charges.shape[1], len(s1), s1[-1], len(s2), s2[-1])
