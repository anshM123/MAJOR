"""Smooth penalty search for single-product certificates (all variables jointly).
Parametrisation: J_L = A A^+, J_M = B B^+, Jhat = (J_L (x) J_M)/Tr sigma,  P = Pi R R^+ Pi  (P = J - Q, supported on u^perp (x) out),
constraints  H1 = 2 Jhat - P >= delta,  H2 = (Jhat - P)^{Gamma_in} >= delta   [then Q = Jhat - P satisfies (2a)-(2d)].
objective    lambda_min(sigma^Gamma) + mu * sum (delta - eig)_+^2   (minimise)."""
import numpy as np
from scipy.optimize import minimize
import xlib as X

class Model:
    def __init__(self, DA, DB, rA=None, rB=None, rR=None, cplx=False, mu=1e4, delta=0.0, scale=None, obj='F', eta=0.0):
        self.DA, self.DB, self.cplx = DA, DB, cplx
        self.mA, self.mB = 3 * DA, 3 * DB
        self.N = self.mA * self.mB
        self.rA = rA or self.mA; self.rB = rB or self.mB; self.rR = rR or self.N
        self.U = X.umat(DA, DB)
        D = min(DA, DB)
        # Pi = I - (u u^T / D) (x) I_out  in (A_in,A_out,B_in,B_out) ordering
        self.Pi = np.eye(self.N) - self.U @ self.U.T / D
        self.P_G = X.pt_lin(self.N, DA, DB)
        self.mu, self.delta = mu, delta
        self.obj = obj
        self.eta = eta
        self.F = X.F3(); u3 = np.eye(3).reshape(-1); self.Phi = np.outer(u3, u3) / 3
        self.scale = scale if scale is not None else self.N  # eigenvalues of H1,H2 multiplied by this
        self.shapes = [(self.mA, self.rA), (self.mB, self.rB), (self.N, self.rR)]
        self.sizes = [a * b for a, b in self.shapes]

    def unpack(self, x):
        out = []; k = 0
        f = 2 if self.cplx else 1
        for (a, b), n in zip(self.shapes, self.sizes):
            v = x[k:k + f * n]; k += f * n
            M = v[:n].reshape(a, b)
            if self.cplx: M = M + 1j * v[n:].reshape(a, b)
            out.append(M)
        return out

    def pack(self, Ms):
        parts = []
        for M in Ms:
            parts.append(M.real.ravel())
            if self.cplx: parts.append(M.imag.ravel())
        return np.concatenate(parts)

    def G(self, M):
        return X.gamma_in(M, self.DA, self.DB)

    def parts(self, x):
        A, B, R = self.unpack(x)
        JL = A @ A.conj().T; JM = B @ B.conj().T
        J = np.kron(JL, JM)
        s = np.real(np.trace(self.U.T @ J @ self.U))
        Jh = J / s
        PR = self.Pi @ R
        P = PR @ PR.conj().T
        return A, B, R, JL, JM, J, s, Jh, P

    def fg(self, x):
        A, B, R, JL, JM, J, s, Jh, P = self.parts(x)
        U, Pi, sc, mu, dl = self.U, self.Pi, self.scale, self.mu, self.delta
        sig = U.T @ Jh @ U
        w3, V3 = np.linalg.eigh(X.ptB(sig))
        if self.obj == 'F':   # Tr(F sigma)/3 = <Phi|sigma^Gamma|Phi>
            f = np.real(np.trace(self.F @ sig)) / 3
            G3 = self.Phi
        else:
            f = w3[0]
            G3 = np.outer(V3[:, 0], V3[:, 0].conj())      # d lmin / d sigma^Gamma
        H1 = sc * (2 * Jh - P); H2 = sc * self.G(Jh - P)
        w1, V1 = np.linalg.eigh(H1); w2, V2 = np.linalg.eigh(H2)
        v1 = np.maximum(dl - w1, 0); v2 = np.maximum(dl - w2, 0)
        f += mu * (v1 @ v1 + v2 @ v2)
        G1 = (V1 * (-2 * mu * v1)) @ V1.conj().T * sc
        G2 = (V2 * (-2 * mu * v2)) @ V2.conj().T * sc
        # gradients wrt Jh and P (as matrices, df = Re Tr(G dH))
        GJ = 2 * G1 + self.G(G2) + U @ X.ptB(G3) @ U.T
        if self.eta > 0:   # sigma >= eta I/9  (penalised, scale 9)
            w4, V4 = np.linalg.eigh(9 * sig - self.eta * np.eye(9))
            v4 = np.maximum(-w4, 0)
            f += mu * (v4 @ v4)
            G4 = (V4 * (-2 * mu * v4)) @ V4.conj().T * 9
            GJ = GJ + U @ G4 @ U.T
        GP = -G1 - self.G(G2)
        # Jh = J/s
        GJp = GJ / s - np.real(np.sum(GJ.conj() * J)) / s ** 2 * (U @ U.T)  # careful: <G,J>=Re Tr(G J)
        GJp = (GJp + GJp.conj().T) / 2
        mA, mB = self.mA, self.mB
        T = GJp.reshape(mA, mB, mA, mB)
        GL = np.einsum('ikjl,lk->ij', T, JM)
        GM = np.einsum('kilj,lk->ij', T, JL)
        gA = 2 * GL @ A; gB = 2 * GM @ B
        GPs = Pi @ GP @ Pi
        gR = 2 * GPs @ R
        if not self.cplx:
            gA, gB, gR = gA.real, gB.real, gR.real
        return f, self.pack([gA, gB, gR]), (w3[0], w1[0] / sc, w2[0] / sc, np.real(np.trace(self.F @ sig)))

    def run(self, x0, maxiter=3000):
        res = minimize(lambda x: self.fg(x)[:2], x0, jac=True, method='L-BFGS-B',
                       options={'maxiter': maxiter, 'maxcor': 30, 'ftol': 1e-15, 'gtol': 1e-12, 'maxls': 100})
        return res.x, self.fg(res.x)[2], res

    def init_from(self, JL, JM, Pmat=None, rng=None, eps=0.0):
        def fac(Jm, r):
            w, V = np.linalg.eigh(Jm); w = np.maximum(w, 0)
            F = V * np.sqrt(w)
            F = F[:, ::-1][:, :r]
            return F
        A = fac(JL, self.rA); B = fac(JM, self.rB)
        if Pmat is None:
            R = np.zeros((self.N, self.rR))
        else:
            R = fac(Pmat, self.rR)
        if rng is not None and eps > 0:
            A = A + eps * rng.normal(size=A.shape) * np.abs(A).max()
            B = B + eps * rng.normal(size=B.shape) * np.abs(B).max()
            R = R + eps * rng.normal(size=R.shape) * (np.abs(R).max() + 1e-3)
        if self.cplx:
            A = A.astype(complex); B = B.astype(complex); R = R.astype(complex)
        return self.pack([A, B, R])
