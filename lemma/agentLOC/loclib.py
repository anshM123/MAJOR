"""agentLOC: second-order analysis of f(C) = 2||C||^2 - sum_i ||Tr_i C||^2 on
V = {rank C <= 2} cap {Tr_J C = 0, |J| >= 2}  in (C^3)^{(x)n}.
Parametrisation C = X Y^dag, X,Y in C^{D x 2}; gauge fixed by Y0^dag Ydot = 0.
Real parameter vector p (length 8D-8): Xdot (2D complex), eta ((D-2) x 2 complex), Ydot = Qperp eta.
"""
import numpy as np, itertools, string
import scipy.linalg as sla

L = string.ascii_letters


def ptr(Cb, J, n, d=3):
    """batched partial trace over sites J. Cb: (B, D, D) -> (B, d^{n-|J|}, d^{n-|J|})"""
    B = Cb.shape[0]
    T = Cb.reshape((B,) + (d,) * (2 * n))
    r = list(L[:n]); c = list(L[n:2 * n])
    for j in J:
        c[j] = r[j]
    keep_r = [r[i] for i in range(n) if i not in J]; keep_c = [c[i] for i in range(n) if i not in J]
    s = 'Z' + ''.join(r) + ''.join(c) + '->Z' + ''.join(keep_r) + ''.join(keep_c)
    m = d ** (n - len(J))
    return np.einsum(s, T).reshape(B, m, m)


def embed(T, J, n, d=3):
    """adjoint of Tr_J : T (on sites J^c) -> T (x) I_J  as D x D"""
    m = n - len(J)
    Tt = T.reshape((d,) * (2 * m))
    E = np.eye(d)
    # build via einsum
    rest = [i for i in range(n) if i not in J]
    r = list(L[:n]); c = list(L[n:2 * n])
    ins = [Tt]; subs = [''.join(r[i] for i in rest) + ''.join(c[i] for i in rest)]
    for j in J:
        ins.append(E); subs.append(r[j] + c[j])
    s = ','.join(subs) + '->' + ''.join(r) + ''.join(c)
    D = d ** n
    return np.einsum(s, *ins).reshape(D, D)


def pairs(n):
    return list(itertools.combinations(range(n), 2))


def Lop(Cb, n):
    """slice map: all pair traces, flattened complex (B, npairs * 9^{n-2})"""
    return np.concatenate([ptr(Cb, P, n).reshape(Cb.shape[0], -1) for P in pairs(n)], axis=1)


def Lstar(lam, n, d=3):
    m = d ** (n - 2); out = 0
    for k, P in enumerate(pairs(n)):
        out = out + embed(lam[k * m * m:(k + 1) * m * m].reshape(m, m), P, n)
    return out


def S1(Cb, n):
    return sum(np.sum(np.abs(ptr(Cb, (i,), n)) ** 2, axis=(1, 2)) for i in range(n))


def fval(C, n):
    return 2 * np.sum(np.abs(C) ** 2) - S1(C[None], n)[0]


def Fop(C, n):
    """frak F C = 2C - sum_i Tr_i^dag Tr_i C"""
    out = 2 * C
    for i in range(n):
        out = out - embed(ptr(C[None], (i,), n)[0], (i,), n)
    return out


def word(ws, d=3):
    v = np.zeros(d ** len(ws), dtype=complex); v[int(''.join(map(str, ws)), d)] = 1; return v


def onex(u, w):
    n = len(u)
    e = [word([1 if j == i else 0 for j in range(n)]) for i in range(n)]
    h = [word([0 if j == i else 1 for j in range(n)]) for i in range(n)]
    z = sum(u[i] * e[i] for i in range(n)); b = sum(w[i] * h[i] for i in range(n))
    a = sum(w[i] * e[i] for i in range(n)); v = -sum(u[i] * h[i] for i in range(n))
    return np.column_stack([z, a]), np.column_stack([b, v])


class Point:
    def __init__(self, X0, Y0, n, tol=1e-9, verbose=True):
        # SVD frame
        C0 = X0 @ Y0.conj().T
        U, s, Vh = np.linalg.svd(C0)
        self.s = s[:2]
        X0 = U[:, :2] * np.sqrt(s[:2]); Y0 = Vh[:2].conj().T * np.sqrt(s[:2])
        self.X0, self.Y0, self.C0, self.n = X0, Y0, X0 @ Y0.conj().T, n
        D = X0.shape[0]; self.D = D
        # sector-adapted complement basis: qubit-block complement of ran Y0, then leakage basis vectors
        digits = np.array([[int(c) for c in np.base_repr(r, 3).zfill(n)] for r in range(D)])
        self.digits = digits
        qb = np.where(np.all(digits < 2, axis=1))[0]; lk = np.where(np.any(digits == 2, axis=1))[0]
        if np.linalg.norm(Y0[lk]) < 1e-12 and np.linalg.norm(X0[lk]) < 1e-12:
            Yq = Y0[qb]
            Qq = np.linalg.qr(np.column_stack([Yq, np.random.default_rng(0).standard_normal((len(qb), len(qb) - 2))]))[0][:, 2:]
            Qp = np.zeros((D, D - 2), complex); Qp[qb, :len(qb) - 2] = Qq
            Qp[lk, len(qb) - 2 + np.arange(len(lk))] = 1
            self.qubit = True
            # sector label of each eta row: -1 = qubit, else bitmask of 2-positions
            self.eta_lab = np.concatenate([-np.ones(len(qb) - 2, int), [int(sum(1 << (n - 1 - k) for k in range(n) if digits[r, k] == 2)) for r in lk]])
            self.x_lab = np.array([int(sum(1 << (n - 1 - k) for k in range(n) if digits[r, k] == 2)) if r in set(lk) else -1 for r in range(D)])
        else:
            Qp = np.linalg.qr(np.column_stack([Y0, np.random.default_rng(0).standard_normal((D, D - 2))]))[0][:, 2:]
            self.qubit = False
        self.Qp = Qp
        self.Px = X0 @ np.linalg.pinv(X0)        # projector on ran X0
        self.Py = Y0 @ np.linalg.pinv(Y0)
        self.npar = 8 * D - 8
        self.verbose = verbose
        self.slice_res = np.linalg.norm(Lop(self.C0[None], n)) / np.linalg.norm(self.C0)
        self.f0 = fval(self.C0, n) / np.sum(np.abs(self.C0) ** 2)

    def XY(self, P):
        """P: (B, npar) real -> Xd (B,D,2), Yd (B,D,2)"""
        D = self.D; B = P.shape[0]
        Xd = (P[:, :2 * D] + 1j * P[:, 2 * D:4 * D]).reshape(B, D, 2)
        m = 2 * (D - 2)
        eta = (P[:, 4 * D:4 * D + m] + 1j * P[:, 4 * D + m:4 * D + 2 * m]).reshape(B, D - 2, 2)
        Yd = self.Qp[None] @ eta
        return Xd, Yd

    def Cdot(self, P):
        Xd, Yd = self.XY(P)
        return Xd @ self.Y0.conj().T[None] + self.X0[None] @ np.conj(np.transpose(Yd, (0, 2, 1)))

    def to_p(self, Cd):
        """tangent operator -> parameter vector"""
        X0, Y0 = self.X0, self.Y0
        Xd = Cd @ Y0 @ np.linalg.inv(Y0.conj().T @ Y0)
        R = Cd - Xd @ Y0.conj().T
        Ydh = np.linalg.inv(X0.conj().T @ X0) @ X0.conj().T @ R
        Yd = Ydh.conj().T
        eta = self.Qp.conj().T @ Yd
        res = np.linalg.norm(Xd @ Y0.conj().T + X0 @ (self.Qp @ eta).conj().T - Cd)
        D = self.D
        return np.concatenate([Xd.real.ravel(), Xd.imag.ravel(), eta.real.ravel(), eta.imag.ravel()]), res

    def build_A(self, chunk=64):
        n = self.n; N = self.npar; rows = []
        F0 = Fop(self.C0, n); self.F0 = F0
        g = np.zeros(N)
        for s0 in range(0, N, chunk):
            P = np.zeros((min(chunk, N - s0), N)); P[np.arange(P.shape[0]), s0 + np.arange(P.shape[0])] = 1
            Cd = self.Cdot(P)
            l = Lop(Cd, n)
            rows.append(np.concatenate([l.real, l.imag], axis=1))
            g[s0:s0 + P.shape[0]] = 2 * np.real(np.einsum('ij,bij->b', F0.conj(), Cd))
        self.A = np.concatenate(rows, axis=0).T   # (ncons_real, npar)
        self.g = g

    def analyse(self, tol=1e-8):
        n = self.n
        A = self.A
        if A.shape[0] >= A.shape[1]:
            U, sv, Vh = np.linalg.svd(A, full_matrices=False)
        else:
            U, sv, Vh = np.linalg.svd(A, full_matrices=True)
        rk = int(np.sum(sv > tol * sv[0]))
        self.rank = rk; self.sv = sv
        self.K = Vh[rk:].T             # kernel basis (npar x k)
        self.Ur = U[:, :rk]
        # Lagrange multiplier
        lam = U[:, :rk] @ ((Vh[:rk] @ self.g) / sv[:rk])
        self.stat_res = np.linalg.norm(A.T @ lam - self.g) / max(np.linalg.norm(self.g), 1e-300)
        self.gnorm = np.linalg.norm(self.g)
        half = A.shape[0] // 2
        Lam = lam[:half] + 1j * lam[half:]
        self.W = 2 * self.F0 - Lstar(Lam, n)
        # W should be normal to rank-2 tangent: check
        self.W_tan = np.linalg.norm(self.W - (np.eye(self.D) - self.Px) @ self.W @ (np.eye(self.D) - self.Py)) / max(np.linalg.norm(self.W), 1e-300)
        k = self.K.shape[1]; self.k = k
        P = self.K.T
        Cd = self.Cdot(P); Xd, Yd = self.XY(P)
        self.Cd = Cd; self.Xd = Xd; self.Yd = Yd
        Cf = Cd.reshape(k, -1)
        G = np.real(Cf.conj() @ Cf.T)
        T1 = [ptr(Cd, (i,), n).reshape(k, -1) for i in range(n)]
        HF = 2 * G - sum(np.real(t.conj() @ t.T) for t in T1)
        # second-order term Re<W, Xa Yb^dag>
        WY = np.einsum('ij,bjr->bir', self.W, Yd)        # W Yd_b
        M = np.real(np.einsum('air,bir->ab', Xd.conj(), WY))   # <Xd_a, W Yd_b> = Tr(Xa^dag W Yb)
        # Re<W, Xa Yb^dag> = Re Tr(W^dag Xa Yb^dag) = Re conj(Tr(Yb^dag ... )) -> Re Tr(Xa^dag W Yb)
        H2 = 0.5 * (M + M.T)
        self.G, self.HF, self.H2 = G, HF, H2
        self.H = HF + H2
        return self

    def obstruction(self, chunk=256):
        """max over pairs of ||proj_{(im A)^perp} L(Xa Yb^dag + Xb Ya^dag)|| relative"""
        n, k = self.n, self.k
        idx = [(a, b) for a in range(k) for b in range(a, k)]
        worst = 0.; Q = []
        for s0 in range(0, len(idx), chunk):
            ab = idx[s0:s0 + chunk]
            a = np.array([x[0] for x in ab]); b = np.array([x[1] for x in ab])
            Ob = self.Xd[a] @ np.conj(np.transpose(self.Yd[b], (0, 2, 1))) + self.Xd[b] @ np.conj(np.transpose(self.Yd[a], (0, 2, 1)))
            l = Lop(Ob, n); c = np.concatenate([l.real, l.imag], axis=1)
            r = c - (c @ self.Ur) @ self.Ur.T
            Q.append(r)
            worst = max(worst, np.max(np.linalg.norm(r, axis=1)))
        self.Qres = np.concatenate(Q, axis=0); self.Qidx = idx
        return worst

    def coords(self, Cd):
        """tangent operator -> coordinates in kernel basis (least squares); returns coeffs, residual"""
        p, res = self.to_p(Cd)
        c = self.K.T @ p
        return c, np.linalg.norm(self.K @ c - p) / max(np.linalg.norm(p), 1e-300), res

    def sym_dirs(self):
        """local-unitary conjugation generators, scaling, phase"""
        n, C0 = self.n, self.C0; out = []
        basis = []
        for a in range(3):
            for b in range(3):
                if a == b:
                    h = np.zeros((3, 3), complex); h[a, a] = 1; basis.append(h)
                elif a < b:
                    h = np.zeros((3, 3), complex); h[a, b] = h[b, a] = 1; basis.append(h)
                    h = np.zeros((3, 3), complex); h[a, b] = -1j; h[b, a] = 1j; basis.append(h)
        for i in range(n):
            for h in basis:
                Hf = embed(h, [j for j in range(n) if j != i], n)
                out.append(1j * (Hf @ C0 - C0 @ Hf))
        out.append(C0.copy()); out.append(1j * C0)
        return out


def span_coords(pt, ops):
    cols = []
    for O in ops:
        c, r1, r2 = pt.coords(O)
        cols.append(c)
    return np.array(cols).T


def gen_eig(H, G, Sub=None, tol=1e-10):
    """eigenvalues of H relative to G, optionally on complement (G-orthogonal) of span Sub"""
    w, V = np.linalg.eigh(G)
    Gi = V @ np.diag(w ** -0.5) @ V.T
    Hn = Gi @ H @ Gi
    if Sub is not None and Sub.shape[1] > 0:
        S = np.linalg.inv(Gi) @ Sub   # in normalised coords
        Us, ss, _ = np.linalg.svd(S, full_matrices=False)
        Us = Us[:, ss > tol * ss[0]]
        Pp = np.eye(H.shape[0]) - Us @ Us.T
        Bc = np.linalg.svd(Pp)[0][:, :H.shape[0] - Us.shape[1]]
        Hn = Bc.T @ Hn @ Bc
        return np.linalg.eigvalsh(Hn), Bc, Gi
    return np.linalg.eigvalsh(Hn), None, Gi


def param_labels(pt):
    """for qubit-supported points: label of each real parameter: ('q',) qubit, ('x',S) ran-leak, ('y',S) coran-leak"""
    D = pt.D
    xl = np.repeat(pt.x_lab, 2)          # Xd (D,2) raveled row-major
    yl = np.repeat(pt.eta_lab, 2)
    labs = []
    for part in (xl, xl):
        labs += [('q',) if l == -1 else ('x', l) for l in part]
    for part in (yl, yl):
        labs += [('q',) if l == -1 else ('y', l) for l in part]
    return labs


def sector_analysis(pt, tol=1e-8):
    """per charge sector: kernel dim, Hessian eigenvalues (H = HF + H2 restricted)"""
    labs = param_labels(pt); secs = sorted(set(labs), key=str)
    out = {}
    for sec in secs:
        idx = np.array([i for i, l in enumerate(labs) if l == sec])
        A = pt.A[:, idx]
        U, sv, Vh = np.linalg.svd(A, full_matrices=True)
        rk = int(np.sum(sv > tol * pt.sv[0])) if len(sv) else 0
        K = np.zeros((pt.npar, len(idx) - rk)); K[idx] = Vh[rk:].T
        out[sec] = (idx, K)
    return out
