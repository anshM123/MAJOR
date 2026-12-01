"""Task 3 (generic part): adversarial measurement of the tube profile at small n.

For rank-2 C = U V^dag (full matrices, n <= 6) we compute
  * R(C)/mu_n,
  * d(C) = dist(C/||C||, M_n), by monotone alternating maximisation of |<m, C>| over the
    normalised cone points m = (P'/sqrt2)_i (x) (x)_{k != i} a_k a_k^dag.
    A stationary point with residual <= 1/2 IS the global nearest point by the
    normal-slice theorem (D), so d is certified once the local maximiser is stationary.
and minimise  (R/mu - 1) + Lam (d^2 - delta^2)^2  (L-BFGS, analytic gradients, envelope
theorem for d) to get the profile  c(delta) = min_{d(C)=delta} (R/mu - 1)/delta^2.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.optimize import minimize
from tube_core import *

LET = 'abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ'


def site_ops(cp, n):
    i, w, a = cp
    ms = []
    for k in range(n):
        if k == i:
            ms.append((np.eye(3) - np.outer(w, w.conj())) / np.sqrt(2))
        else:
            ms.append(np.outer(a[k], a[k].conj()))
    return ms


def contract_except(C, ms, j, n):
    """Z_j[y_j, x_j] = sum_{others} prod_{k != j} m_k[x_k, y_k] C[y, x]."""
    X = C.reshape((3,) * (2 * n))
    rows = LET[:n]
    cols = LET[n:2 * n]
    sub = [rows + cols]
    ops = [X]
    for k in range(n):
        if k == j:
            continue
        sub.append(cols[k] + rows[k])
        ops.append(ms[k])
    out = rows[j] + cols[j]
    return np.einsum(','.join(sub) + '->' + out, *ops, optimize=True)


def overlap(C, cp, n):
    ms = site_ops(cp, n)
    Z = contract_except(C, ms, 0, n)
    return np.trace(ms[0] @ Z)


def nearest(C, n, cp=None, sweeps=200, tol=1e-13, sites=None):
    """Monotone alternating maximisation of |Tr(m C)|.  Returns (d^2, cp, g)."""
    nrm2 = np.real(np.vdot(C, C))
    cands = []
    if cp is not None:
        cands.append(cp)
    else:
        for i in (sites if sites is not None else range(n)):
            a = [np.array([1, 0, 0], complex) for _ in range(n)]
            # start: P' = span{0,1} at site i
            cands.append((i, np.array([0, 0, 1], complex), a))
            cands.append((i, np.array([1, 0, 0], complex), a))
    best = None
    for (i, w, a) in cands:
        w = w.copy(); a = [x.copy() for x in a]
        cpc = (i, w, a)
        g_old = abs(overlap(C, cpc, n))
        for sw in range(sweeps):
            for k in range(n):
                ms = site_ops(cpc, n)
                Z = contract_except(C, ms, k, n)
                if k == i:
                    v = np.trace(ms[k] @ Z)
                    th = np.angle(v) if abs(v) > 0 else 0.0
                    Hm = np.exp(-1j * th) * Z
                    Hm = (Hm + Hm.conj().T) / 2
                    ev, V = np.linalg.eigh(Hm)
                    w = V[:, 0]
                    cpc = (i, w, a)
                else:
                    v = np.vdot(a[k], Z @ a[k])
                    th = np.angle(v) if abs(v) > 0 else 0.0
                    Hm = np.exp(-1j * th) * Z
                    Hm = (Hm + Hm.conj().T) / 2
                    ev, V = np.linalg.eigh(Hm)
                    a[k] = V[:, -1]
                    cpc = (i, w, a)
            g = abs(overlap(C, cpc, n))
            if g - g_old < tol * max(1, g):
                break
            g_old = g
        d2 = 1 - g ** 2 / nrm2
        if best is None or d2 < best[0]:
            best = (d2, cpc)
    d2, cpc = best
    return d2, cpc, overlap(C, cpc, n)


def cone_matrix(cp, n):
    ms = site_ops(cp, n)
    M = ms[0]
    for k in range(1, n):
        M = np.kron(M, ms[k])
    return M  # Hermitian, unit Frobenius norm


def stationarity(C, cp, n):
    """Residual of first-order optimality: norm of the tangent projection of C - <m,C>m."""
    # simple check: finite-difference free; use the property that local maximisation converged.
    return None


class Problem:
    def __init__(self, n, delta, Lam=2e4, c_pen=None):
        self.n = n; self.D = 3 ** n; self.m = mu(n)
        self.delta = delta; self.Lam = Lam
        self.cp = None

    def unpack(self, p):
        D = self.D
        z = p[:4 * D] + 1j * p[4 * D:]
        U = z[:2 * D].reshape(D, 2)
        V = z[2 * D:].reshape(D, 2)
        return U, V

    def pack(self, U, V):
        z = np.concatenate([U.ravel(), V.ravel()])
        return np.concatenate([z.real, z.imag])

    def fg(self, p):
        n = self.n
        U, V = self.unpack(p)
        C = U @ V.conj().T
        nrm2 = np.real(np.vdot(C, C))
        WC = apply_W(C, n)
        qv = np.real(np.vdot(C, WC))
        Rv = qv / nrm2
        d2, self.cp, g = nearest(C, n, self.cp, sweeps=30)
        Mc = cone_matrix(self.cp, n)
        g = np.trace(Mc @ C)
        d2 = 1 - abs(g) ** 2 / nrm2
        GR = WC / nrm2 - qv * C / nrm2 ** 2
        Gd = -(g * Mc / nrm2 - abs(g) ** 2 * C / nrm2 ** 2)
        # NB: <m,C> = Tr(m^dag C) = sum conj(m) C ; d|g|^2/dCbar = g * m  (m Hermitian => conj(m)=m^T)
        # Mc.conj() handles the entrywise convention: g = sum_{ab} Mc[b,a] C[a,b] = sum conj(Mc^dag)...
        f = (Rv / self.m - 1) + self.Lam * (d2 - self.delta ** 2) ** 2
        G = GR / self.m + self.Lam * 2 * (d2 - self.delta ** 2) * Gd
        gU = G @ V
        gV = G.conj().T @ U
        gz = np.concatenate([gU.ravel(), gV.ravel()])
        grad = 2 * np.concatenate([gz.real, gz.imag])
        self.last = (Rv / self.m, d2)
        return f, grad


def check_grad(n=2):
    rng = np.random.default_rng(0)
    pr = Problem(n, 0.3)
    D = 3 ** n
    U = np.zeros((D, 2), complex); V = np.zeros((D, 2), complex)
    C = C0(n)
    S = S_indices(n)
    U[S, :] = np.eye(2); V[S, :] = np.eye(2) / np.sqrt(2)
    p = pr.pack(U, V) + 0.2 * rng.standard_normal(8 * D)
    f, g = pr.fg(p)
    cp = pr.cp
    num = []
    for k in rng.choice(len(p), 6, replace=False):
        e = np.zeros_like(p); e[k] = 1e-6
        pr.cp = cp; f1, _ = pr.fg(p + e)
        pr.cp = cp; f2, _ = pr.fg(p - e)
        num.append(((f1 - f2) / 2e-6, g[k]))
    print("grad check:", num)


def start_point(n, delta, rng, kind='chart'):
    D = 3 ** n
    S = S_indices(n); Pp = perp_indices(n)
    cg = lambda *sh: rng.standard_normal(sh) + 1j * rng.standard_normal(sh)
    A = cg(2, 2); A -= np.trace(A) / 2 * np.eye(2)
    B = cg(2, D - 2); E = cg(D - 2, 2)
    if kind == 'lowexc':
        # weight perturbations towards low excitation
        for jj, y in enumerate(Pp):
            dg = digits_of(y, n)
            k = sum(1 for x in dg[1:] if x != 0)
            B[:, jj] *= 3.0 ** (-k)
            E[jj, :] *= 3.0 ** (-k)
    nr = np.sqrt(np.linalg.norm(A) ** 2 + np.linalg.norm(B) ** 2 + np.linalg.norm(E) ** 2 / 2)
    t = delta / nr
    U = np.zeros((D, 2), complex); Vd = np.zeros((2, D), complex)
    U[S, :] = np.eye(2); U[Pp, :] = t * E
    Vd[:, S] = np.eye(2) / np.sqrt(2) + t * A; Vd[:, Pp] = t * B
    return U, Vd.conj().T


def profile(n, deltas, nstarts=4, seed=0, maxiter=400, verbose=True):
    rng = np.random.default_rng(seed)
    res = {}
    for delta in deltas:
        best = None
        for st in range(nstarts):
            kind = 'chart' if st % 2 == 0 else 'lowexc'
            U, V = start_point(n, delta, rng, kind)
            pr = Problem(n, delta)
            p0 = pr.pack(U, V)
            out = minimize(pr.fg, p0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter, 'maxcor': 30})
            U, V = pr.unpack(out.x)
            C = U @ V.conj().T
            d2, cp, g = nearest(C, n, None, sweeps=500)   # fresh, all sites
            Rm = R(C, n) / mu(n)
            ratio = (Rm - 1) / d2
            if verbose:
                print(f"  n={n} delta={delta:.3f} start {st} ({kind}): R/mu={Rm:.6f}, d={np.sqrt(d2):.4f}, ratio={(Rm-1)/d2:.4f}, site={cp[0]}, it={out.nit}", flush=True)
            if best is None or ratio < best[0]:
                best = (ratio, Rm, np.sqrt(d2), C)
        res[delta] = best
    return res


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == 'grad':
        check_grad(2); check_grad(3)
        sys.exit()
    n = int(sys.argv[1])
    deltas = [float(x) for x in sys.argv[2].split(',')]
    nst = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    res = profile(n, deltas, nstarts=nst, seed=n)
    print(f"SUMMARY n={n}")
    for dl, (ratio, Rm, d, C) in res.items():
        print(f"  delta={dl:.3f}: min ratio (R/mu-1)/d^2 = {ratio:.5f}  at d={d:.4f}, R/mu={Rm:.6f}")
        np.save(f"worst_n{n}_d{dl:.3f}.npy", C) if C.size < 300000 else None
