"""Adversarial search for anchors WITHOUT a strong completion (Xiong Open Problem 1), inside a symmetric
family where the SDP block-diagonalises.  Inner: max over Y of smoothed t3 (SymFO).  Outer: descend t3 in the
anchor parameters using the envelope theorem (a enters the B-formulation only through P_a = aa^T (x) I).
"""
import numpy as np, time, sys
from ycore import *; from anchors import *; from symsdp import *

class AdvFO(SymFO):
    def __init__(self, S, a, perms, charges, seed=0, csh=10.0, mode='strong'):
        self.S = S; self.N = N = S.N; self.mode = mode
        rng = np.random.default_rng(seed)
        self.nperm = len(perms); self.ntorus = charges.shape[1]
        t0 = time.time()
        self.r1 = Rep(N, perms, charges, +1, rng); self.r2 = Rep(N, perms, charges, -1, rng)
        self.setup_time = time.time() - t0
        self.H = S.H.real; self.W1 = self.r1.compress(S.W.real); self.csh = csh
        self.nfev = 0
        self.set_anchor(a)
    def set_anchor(self, a):
        a = np.real(a); a = a/np.linalg.norm(a); self.a = a; N = self.N
        Pa = np.kron(np.outer(a, a), np.eye(N))
        self.Pa1 = self.r1.compress(Pa); self.Pp1 = [np.eye(len(P)) - P for P in self.Pa1]
        o = anchor_objects(self.S, a.astype(complex)); Q = o['Q'].real
        self.B0 = [Pp @ X @ Pp for Pp, X in zip(self.Pp1, self.r1.compress(self.S.W.real - Q))]
    def fg_full(self, Yl, beta):
        out, Bl = self.blocks(Yl)
        dims = [self.r1.dims]*(len(out)-1) + [self.r2.dims]
        eig = [[sl.eigh(M, driver='evr', check_finite=False) for M in grp] for grp in out]
        if getattr(self, 'lowpen', None) is None:
            lmin = min(w[0] for grp in eig for w, V in grp)
            Z = sum(dd*np.exp(-beta*(w - lmin)).sum() for grp, ds in zip(eig, dims) for (w, V), dd in zip(grp, ds))
            f = lmin - np.log(Z)/beta
            Gs = [[(V*(np.exp(-beta*(w - lmin))/Z)) @ V.T for w, V in grp] for grp in eig]
        else:
            # t_lo: softmin of the lower cap 2W - B, quadratic penalty rho*||neg||^2 on upper and J(K) blocks
            rho = self.lowpen
            e2 = eig[1]; lmin2 = min(w[0] for w, V in e2)
            Z = sum(dd*np.exp(-beta*(w - lmin2)).sum() for (w, V), dd in zip(e2, dims[1]))
            f = lmin2 - np.log(Z)/beta
            G2 = [(V*(np.exp(-beta*(w - lmin2))/Z)) @ V.T for w, V in e2]
            Gpen = []
            for gi in (0, 2):
                gg = []
                for (w, V), dd in zip(eig[gi], dims[gi]):
                    wn = np.minimum(w, 0.0)
                    f -= rho*dd*np.sum(wn**2)
                    gg.append((V*(-2*rho*wn)) @ V.T)
                Gpen.append(gg)
            Gs = [Gpen[0], G2, Gpen[1]]
            lmin = lmin2
            self.negs = (min(w[0] for w, V in eig[0]), min(w[0] for w, V in eig[2]))
        d1 = self.r1.dims
        GB = [dd*G for G, dd in zip(Gs[0], d1)]
        if self.mode == 'strong':
            GB = [g - dd*G for g, G, dd in zip(GB, Gs[1], d1)]
        T = pt(self.r2.expand1(Gs[-1]), self.N)
        Tc = self.r1.compress(self.r1.twirl(T))
        GB = [g - dd*t for g, t, dd in zip(GB, Tc, d1)]
        GY = [Pp @ g @ Pp for Pp, g in zip(self.Pp1, GB)]
        # envelope gradient wrt P_a (single-copy block compressions)
        F = [-(g @ Pp @ Y + Y @ Pp @ g) + self.csh*dd*G1 for g, Pp, Y, dd, G1 in zip(GB, self.Pp1, Yl, d1, Gs[0])]
        Ff = sum(V @ Fl @ V.T for V, Fl in zip(self.r1.V, F))
        N = self.N
        Fin = np.einsum('ioj o->ij'.replace(' ', ''), Ff.reshape(N, N, N, N))
        Fin = (Fin + Fin.T)/2
        ga = 2*Fin @ self.a
        return f, GY, lmin, ga
    def inner(self, Yl, beta, maxiter):
        best = [-np.inf, Yl]
        def fun(x):
            Y = self.unpack(x)
            f, GY, lmin, _ = self.fg_full(Y, beta)
            if lmin > best[0]: best[0] = lmin; best[1] = [y.copy() for y in Y]
            return -f, -self.pack(GY)
        r = minimize(fun, self.pack(Yl), jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, maxcor=20, gtol=1e-12, ftol=1e-15))
        Y = self.unpack(r.x)
        return best[0], best[1], Y

def run(S, basis, theta0, perms, charges, beta=300, outer=40, inner_it=40, eta=0.3, tag='adv', log=print, lowpen=None):
    a0 = basis @ theta0
    af = AdvFO(S, a0, perms, charges)
    af.lowpen = lowpen
    log('%s setup %s' % (tag, af.info()))
    theta = theta0/np.linalg.norm(basis @ theta0)
    Y = af.B0
    tbest, Ybest = af.inner(Y, 100, 150)[:2]
    Y = Ybest
    hist = []
    for it in range(outer):
        af.set_anchor(basis @ theta)
        t3, Yb, Y = af.inner(Y, beta, inner_it)
        f, GY, lmin, ga = af.fg_full(Y, beta)
        a = basis @ theta; na = np.linalg.norm(a)
        # gradient wrt theta of f(a/|a|)
        gu = ga - (ga @ af.a)*af.a
        gth = basis.T @ gu / na
        hist.append((t3, f, theta.copy()))
        negs = getattr(af, 'negs', (0, 0)) if lowpen else (0, 0)
        log('%s it %d  negs=(%.1e,%.1e) t>=%.6f  f=%.6f |g|=%.3e  a=%s' % (tag, it, negs[0], negs[1], t3, f, np.linalg.norm(gth), np.round(af.a[np.abs(af.a) > 1e-3][:8], 3)))
        theta = theta - eta*gth/max(np.linalg.norm(gth), 1e-12)*min(1.0, 50*abs(f) + 0.02)
        theta = theta/np.linalg.norm(basis @ theta)
        Y = Yb if t3 > -np.inf else Y
    return hist
