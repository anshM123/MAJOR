"""First-order solver (smoothed eigenvalue maximisation + L-BFGS) for Xiong's fixed-W strong completion
(Thm 2.3) at a single anchor, for k = 3 (N^2 = 729) where interior-point is out of reach.

Variable Y on (a^perp (x) H) (size m = N^2 - N), B = P Y P^*, P = a^perp (x) I  (kernel B(a (x) H) = 0 built in).
Blocks:  M1 = Y (upper residual off the kernel),  M2 = 2W - B (lower cap),  M3 = (W - B)^tau = H - B^tau = J(K).
Measure:  t3(a) = max_Y min_b lambda_min(M_b).   t3 >= 0  <=> strong completion (Xiong Def 2.2(b));
any Y gives a valid (floating point) lower bound on t3 by exact eigenvalues.
weights wts=(w1,w2,w3): blocks are divided by w_b (so e.g. wts=(1,1,1e9) recovers 'X >= 0 only' semantics).
mode='ordinary' drops M2.
"""
import numpy as np, scipy.linalg as sl, time
from scipy.optimize import minimize
from ycore import *

def eigh(M):
    return sl.eigh(M, driver='evr', check_finite=False)

class FO:
    def __init__(self, S, a, mode='strong', real=False, wts=(1.0, 1.0, 1.0)):
        self.S = S; N = S.N; self.N = N
        a = np.asarray(a, complex); a = a/np.linalg.norm(a); self.a = a
        self.real = real
        if real:
            assert np.abs(a.imag).max() < 1e-14
        Vp = np.linalg.svd(a.reshape(N, 1))[0][:, 1:]
        if real: Vp = Vp.real
        self.Vp = Vp
        self.m = (N-1)*N
        dt = float if real else complex
        self.W = S.W.astype(dt); self.H = S.H.astype(dt)
        self.mode = mode; self.wts = wts
        o = anchor_objects(S, a)
        self.Q = o['Q'].real if real else o['Q']
        self.nfev = 0

    def B_of(self, Y):
        N = self.N
        T = Y.reshape(N-1, N, N-1, N)
        T = np.einsum('ai,ixjy->axjy', self.Vp, T)
        T = np.einsum('axjy,bj->axby', T, self.Vp.conj())
        return T.reshape(N*N, N*N)

    def Pstar(self, G):
        N = self.N
        T = G.reshape(N, N, N, N)
        T = np.einsum('ai,axby->ixby', self.Vp.conj(), T)
        T = np.einsum('ixby,bj->ixjy', T, self.Vp)
        return T.reshape(self.m, self.m)

    def blocks(self, Y):
        B = self.B_of(Y)
        bl = [Y/self.wts[0]]
        if self.mode == 'strong':
            bl.append((2*self.W - B)/self.wts[1])
        bl.append((self.H - pt(B, self.N))/self.wts[2])
        return bl

    def margins(self, Y):
        return [np.linalg.eigvalsh(M)[0] for M in self.blocks(Y)]

    def Y0(self):
        """raw Schur remainder: B0 = W - Q_a."""
        P = np.kron(self.Vp, np.eye(self.N))
        Y = P.conj().T @ (self.W - self.Q) @ P
        return (Y + Y.conj().T)/2

    def fg(self, Y, beta):
        bl = self.blocks(Y)
        eig = [eigh(M) for M in bl]
        lmin = min(w[0] for w, V in eig)
        Z = sum(np.exp(-beta*(w - lmin)).sum() for w, V in eig)
        f = lmin - np.log(Z)/beta
        Gs = []
        for w, V in eig:
            p = np.exp(-beta*(w - lmin))/Z
            Gs.append((V*p) @ V.conj().T)
        # gradient wrt Y
        i = 0
        G = Gs[0]/self.wts[0]
        if self.mode == 'strong':
            G = G - self.Pstar(Gs[1])/self.wts[1]
            i = 2
        else:
            i = 1
        G = G - self.Pstar(pt(Gs[i], self.N))/self.wts[-1]
        self.nfev += 1
        return f, G, lmin, Gs

    def solve(self, Y=None, betas=(30, 100, 300, 1000, 3000), maxiter=300, verbose=True, tol_stop=None):
        Y = self.Y0() if Y is None else Y
        m = self.m
        best = (-np.inf, Y)
        for beta in betas:
            def fun(x):
                if self.real:
                    Yx = x.reshape(m, m); Yx = (Yx + Yx.T)/2
                else:
                    Yx = (x[:m*m] + 1j*x[m*m:]).reshape(m, m); Yx = (Yx + Yx.conj().T)/2
                f, G, lmin, _ = self.fg(Yx, beta)
                if lmin > best[0]:
                    best_set(lmin, Yx)
                g = G.reshape(-1)
                if self.real:
                    return -f, -g.real
                return -f, -np.concatenate([g.real, g.imag])
            def best_set(l, Yx):
                nonlocal best
                best = (l, Yx.copy())
            x0 = Y.reshape(-1).real if self.real else np.concatenate([Y.reshape(-1).real, Y.reshape(-1).imag])
            t0 = time.time()
            r = minimize(fun, x0, jac=True, method='L-BFGS-B', options=dict(maxiter=maxiter, maxcor=20, gtol=1e-12, ftol=1e-15))
            Y = best[1]
            if verbose:
                print('   beta=%g  it=%d  f=%.6f  best lmin=%.6f  margins=%s  (%.0fs)' % (beta, r.nit, -r.fun, best[0], np.round(self.margins(Y), 6), time.time()-t0), flush=True)
            if tol_stop is not None and best[0] > tol_stop:
                break
        return best[0], Y
