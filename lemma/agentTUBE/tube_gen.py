"""General-dimension version of the tube machinery (site 1 a qutrit, spectators qutrits or
qubits).  For operators supported on C^3 (x) (C^2)^{(x)(n-1)} (qubit spectators) the form
q = sum_J (-s)^|J| ||Tr_J C||^2 is computed exactly with the qubit W_2 = I - s Omega_2 Omega_2^dag,
because <X, W X> = ||X||^2 - s |Tr X|^2 depends only on the support block.  The cone
distance is computed over cone points whose spectator vectors lie in the support (projecting
a spectator vector onto the support can only increase |<C, m>|), with the rank-2 projector at
any site (at a qubit site it is I_2).

Usage:  python3 -I tube_gen.py <n> <spectator_dim 2|3> <deltas comma> <nstarts> [mode]
mode = 'gen' (generic rank 2, default) or 'r1' (C = P/sqrt2 (x) |p><q|, rank-one spectator block)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize

s = 0.4
r = 0.6
LET = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def mu(n):
    return (1.0 / 3.0) * r ** n


def apply_W(C, dims):
    n = len(dims)
    X = C.reshape(tuple(dims) + tuple(dims))
    for j in range(n):
        d = dims[j]
        tr = np.trace(X, axis1=j, axis2=n + j)
        tr_exp = np.expand_dims(np.expand_dims(tr, j), n + j)
        sh = [1] * (2 * n); sh[j] = d; sh[n + j] = d
        X = X - s * tr_exp * np.eye(d).reshape(sh)
    return X.reshape(C.shape)


def site_ops(cp, dims):
    i, w, a = cp
    ms = []
    for k, d in enumerate(dims):
        if k == i and i >= 0:
            if d == 3:
                ms.append((np.eye(3) - np.outer(w, w.conj())) / np.sqrt(2))
            else:
                ms.append(np.eye(2) / np.sqrt(2))
        else:
            ms.append(np.outer(a[k], a[k].conj()))
    return ms


def contract_except(C, ms, j, dims):
    n = len(dims)
    X = C.reshape(tuple(dims) + tuple(dims))
    rows = LET[:n]; cols = LET[n:2 * n]
    sub = [rows + cols]; ops = [X]
    for k in range(n):
        if k == j:
            continue
        sub.append(cols[k] + rows[k]); ops.append(ms[k])
    return np.einsum(','.join(sub) + '->' + rows[j] + cols[j], *ops, optimize=True)


def overlap(C, cp, dims):
    ms = site_ops(cp, dims)
    return np.trace(ms[0] @ contract_except(C, ms, 0, dims))


def nearest(C, dims, cp=None, sweeps=200, tol=1e-13, sites=None):
    n = len(dims)
    nrm2 = np.real(np.vdot(C, C))
    cands = []
    if cp is not None:
        cands.append(cp)
    elif sites == 'none':
        cands.append((-1, None, [np.eye(d, dtype=complex)[0] for d in dims]))
    else:
        for i in (sites if sites is not None else range(n)):
            a = [np.eye(d, dtype=complex)[0] for d in dims]
            if dims[i] == 3:
                cands.append((i, np.array([0, 0, 1], complex), a))
                cands.append((i, np.array([1, 0, 0], complex), a))
                cands.append((i, np.array([0, 1, 0], complex), a))
            else:
                cands.append((i, None, a))
    best = None
    for (i, w, a) in cands:
        w = None if w is None else w.copy()
        a = [x.copy() for x in a]
        cpc = (i, w, a)
        g_old = abs(overlap(C, cpc, dims))
        for sw in range(sweeps):
            for k in range(n):
                if k == i and dims[k] == 2:
                    continue
                ms = site_ops(cpc, dims)
                Z = contract_except(C, ms, k, dims)
                if k == i:
                    v = np.trace(ms[k] @ Z)
                else:
                    v = np.vdot(a[k], Z @ a[k])
                th = np.angle(v) if abs(v) > 0 else 0.0
                Hm = np.exp(-1j * th) * Z
                Hm = (Hm + Hm.conj().T) / 2
                ev, V = np.linalg.eigh(Hm)
                if k == i:
                    w = V[:, 0]
                else:
                    a[k] = V[:, -1]
                cpc = (i, w, a)
            g = abs(overlap(C, cpc, dims))
            if g - g_old < tol * max(1, g):
                break
            g_old = g
        d2 = 1 - g ** 2 / nrm2
        if best is None or d2 < best[0]:
            best = (d2, cpc)
    return best[0], best[1]


def cone_matrix(cp, dims):
    ms = site_ops(cp, dims)
    M = ms[0]
    for k in range(1, len(dims)):
        M = np.kron(M, ms[k])
    return M


class Problem:
    """minimise (R/mu - 1) + Lam (d^2 - delta^2)^2 over C = U V^dag (rank <= k)."""

    def __init__(self, dims, delta, k=2, Lam=2e4, pre=None):
        self.dims = dims; self.n = len(dims); self.D = int(np.prod(dims)); self.k = k
        self.m = mu(self.n); self.delta = delta; self.Lam = Lam; self.cp = None
        self.pre = pre  # optional fixed left factor: C = pre (x) (p q^dag)
        self.r1 = False  # if True: dims are the m spectator sites, cone = product rank-one, mu -> r^m

    def unpack(self, p):
        Dk = self.Dv * self.k
        z = p[:2 * Dk] + 1j * p[2 * Dk:]
        return z[:Dk].reshape(self.Dv, self.k), z[Dk:].reshape(self.Dv, self.k)

    @property
    def Dv(self):
        return self.D if self.pre is None else self.D // self.pre.shape[0]

    def pack(self, U, V):
        z = np.concatenate([U.ravel(), V.ravel()])
        return np.concatenate([z.real, z.imag])

    def build(self, U, V):
        Y = U @ V.conj().T
        return Y if self.pre is None else np.kron(self.pre, Y)

    def fg(self, p):
        U, V = self.unpack(p)
        C = self.build(U, V)
        nrm2 = np.real(np.vdot(C, C))
        WC = apply_W(C, self.dims)
        qv = np.real(np.vdot(C, WC))
        Rv = qv / nrm2
        d2, self.cp = nearest(C, self.dims, self.cp, sweeps=30, sites=('none' if self.r1 else None))
        Mc = cone_matrix(self.cp, self.dims)
        g = np.trace(Mc @ C)
        d2 = 1 - abs(g) ** 2 / nrm2
        GR = WC / nrm2 - qv * C / nrm2 ** 2
        Gd = -(g * Mc / nrm2 - abs(g) ** 2 * C / nrm2 ** 2)
        f = (Rv / self.m - 1) + self.Lam * (d2 - self.delta ** 2) ** 2
        G = GR / self.m + self.Lam * 2 * (d2 - self.delta ** 2) * Gd
        if self.pre is not None:
            # C = pre (x) Y  =>  dC = pre (x) dY ; G_Y = sum over pre entries conj(pre_ab) G_block(a,b)
            dp = self.pre.shape[0]
            Gb = G.reshape(dp, self.Dv, dp, self.Dv)
            G = np.einsum('ab,aibj->ij', self.pre.conj(), Gb)
        gU = G @ V; gV = G.conj().T @ U
        gz = np.concatenate([gU.ravel(), gV.ravel()])
        return f, 2 * np.concatenate([gz.real, gz.imag])


def start_gen(dims, delta, rng, style):
    """C0 + random perturbation of Frobenius size ~delta (polynomial chart)."""
    n = len(dims); D = int(np.prod(dims))
    def ix(dg):
        v = 0
        for x, d in zip(dg, dims):
            v = v * d + x
        return v
    S = [ix([0] + [0] * (n - 1)), ix([1] + [0] * (n - 1))]
    Pp = [i for i in range(D) if i not in S]
    cg = lambda *sh: rng.standard_normal(sh) + 1j * rng.standard_normal(sh)
    A = cg(2, 2); A -= np.trace(A) / 2 * np.eye(2)
    B = cg(2, D - 2); E = cg(D - 2, 2)
    if style != 'flat':
        base = {'low': 3.0, 'mid': 1.5}[style]
        for jj, y in enumerate(Pp):
            dg = []
            v = y
            for d in dims[::-1]:
                dg.append(v % d); v //= d
            dg = dg[::-1]
            k = sum(1 for x in dg[1:] if x != 0)
            B[:, jj] *= base ** (-k); E[jj, :] *= base ** (-k)
    nr = np.sqrt(np.linalg.norm(A) ** 2 + np.linalg.norm(B) ** 2 + np.linalg.norm(E) ** 2 / 2)
    t = delta / nr
    U = np.zeros((D, 2), complex); Vd = np.zeros((2, D), complex)
    U[S, :] = np.eye(2); U[Pp, :] = t * E
    Vd[:, S] = np.eye(2) / np.sqrt(2) + t * A; Vd[:, Pp] = t * B
    return U, Vd.conj().T


def start_r1(dims_spec, delta, rng, style):
    """p, q near |0...0> (rank-one spectator block)."""
    Dv = int(np.prod(dims_spec))
    cg = lambda *sh: rng.standard_normal(sh) + 1j * rng.standard_normal(sh)
    p = np.zeros(Dv, complex); p[0] = 1
    q = p.copy()
    if style == 'flat':
        p += delta * cg(Dv) / np.sqrt(Dv); q += delta * cg(Dv) / np.sqrt(Dv)
    elif style == 'tilt':  # product tilts on every spectator
        pv = np.array([1.0 + 0j]); qv = np.array([1.0 + 0j])
        m = len(dims_spec)
        for d in dims_spec:
            th = delta * 1.4 / np.sqrt(m)
            u = np.zeros(d, complex); u[0] = 1; u[1] = th / 2
            v = np.zeros(d, complex); v[0] = 1; v[1] = -th / 2
            pv = np.kron(pv, u); qv = np.kron(qv, v)
        p, q = pv, qv
    else:  # low excitation weighting
        m = len(dims_spec)
        wts = np.ones(Dv)
        for y in range(Dv):
            v = y; k = 0
            for d in dims_spec[::-1]:
                k += (v % d != 0); v //= d
            wts[y] = 3.0 ** (-k)
        p += delta * wts * cg(Dv); q += delta * wts * cg(Dv)
    return p.reshape(-1, 1), q.reshape(-1, 1)


def run(n, sd, deltas, nstarts, mode='gen', seed=0, maxiter=500, Lam=2e4):
    dims = [3] + [sd] * (n - 1)
    rng = np.random.default_rng(seed + 100 * n + 7 * sd)
    out = {}
    for delta in deltas:
        best = None
        for st in range(nstarts):
            if mode == 'gen':
                style = ['flat', 'low', 'mid'][st % 3]
                U, V = start_gen(dims, delta, rng, style)
                pr = Problem(dims, delta, k=2, Lam=Lam)
            else:
                # C = P/sqrt2 (x) |p><q|:  R/mu_n = q_m(Y)/(r^m ||Y||^2) and d(C) = d(Y, product rank-one cone)
                style = ['flat', 'tilt', 'low'][st % 3]
                U, V = start_r1(dims[1:], delta, rng, style)
                pr = Problem(dims[1:], delta, k=1, Lam=Lam)
                pr.r1 = True; pr.m = r ** (n - 1)
            res = minimize(pr.fg, pr.pack(U, V), jac=True, method='L-BFGS-B',
                           options={'maxiter': maxiter, 'maxcor': 30})
            U, V = pr.unpack(res.x)
            C = pr.build(U, V)
            d2, cp = nearest(C, pr.dims, None, sweeps=500, sites=('none' if pr.r1 else None))
            WC = apply_W(C, pr.dims)
            Rm = np.real(np.vdot(C, WC)) / np.real(np.vdot(C, C)) / pr.m
            ratio = (Rm - 1) / d2
            print(f"  n={n} sd={sd} {mode} delta={delta:.3f} start {st} ({style}): R/mu={Rm:.6f} d={np.sqrt(d2):.4f} ratio={ratio:.5f} site={cp[0]} it={res.nit}", flush=True)
            if best is None or ratio < best[0]:
                best = (ratio, Rm, np.sqrt(d2), U, V)
        out[delta] = best
    print(f"SUMMARY n={n} sd={sd} mode={mode}")
    for dl, b in out.items():
        print(f"  delta={dl:.3f}: min ratio={b[0]:.5f} at d={b[2]:.4f}, R/mu={b[1]:.6f}", flush=True)
        np.savez_compressed(f"w_{mode}_n{n}_sd{sd}_d{dl:.2f}.npz", U=b[3], V=b[4])
    return out


if __name__ == "__main__":
    n = int(sys.argv[1]); sd = int(sys.argv[2])
    deltas = [float(x) for x in sys.argv[3].split(',')]
    nst = int(sys.argv[4]); mode = sys.argv[5] if len(sys.argv) > 5 else 'gen'
    run(n, sd, deltas, nst, mode)
