# T3: adversarial (max-min) search against the OPTIMISED compression lemma:
#   maximise R(C) = min_{i,P,Q} r(P_i C Q_i) / r(C)  over rank-2 C.
# Inner: BFGS over (nP, nQ) in C^3 (P = I - n n^*/|n|^2) with analytic gradient, warm starts.
# Outer: L-BFGS-B over (U,V) with Danskin gradient.
# mode free | near (C = (U0+eps U1)(V0+eps V1)^*, optimise (U1,V1)) | trunc (restrict to r(C) small by penalty)
import numpy as np, sys
sys.path.insert(0, '.')
from vlib import *
from scipy.optimize import minimize

def ptr_other(X, i, k, d=3):
    return red(X, i, k, d)

def inner_obj(x, C, i, k, pqeq=False):
    nP = x[0:3] + 1j * x[3:6]; nQ = nP if pqeq else x[6:9] + 1j * x[9:12]
    P = perp(nP); Q = np.eye(3) if pqeq == 'one' else perp(nQ)
    CQ = apply_copy(Q, C, i, k, side='R')
    Cc = apply_copy(P, CQ, i, k, side='L')
    n2 = np.vdot(Cc, Cc).real
    WC = Wapply(Cc, k); rr = np.vdot(Cc, WC).real / n2
    H = (WC - rr * Cc) / n2
    A = red(CQ @ H.conj().T, i, k)               # Tr_{not i}(C Q_i H'^*)
    PC = apply_copy(P, C, i, k, side='L')
    Bq = red(H.conj().T @ PC, i, k)              # Tr_{not i}(H'^* P_i C)
    def g(n, A):
        B = A + A.conj().T; nn = np.vdot(n, n).real
        gg = -B @ n / nn + (np.vdot(n, B @ n).real) * n / nn ** 2
        return np.concatenate([2 * gg.real, 2 * gg.imag])
    gP = g(nP, A); gQ = g(nQ, Bq)
    grad = gP if pqeq == 'one' else (gP + gQ if pqeq else np.concatenate([gP, gQ]))
    return rr, grad, (P, Q, H)

def inner_best(C, i, k, starts, pqeq=False):
    best = (np.inf, None)
    for x0 in starts:
        res = minimize(lambda x: inner_obj(x, C, i, k, pqeq)[:2], x0, jac=True, method='BFGS',
                       options={'gtol': 1e-10, 'maxiter': 500})
        if res.fun < best[0]:
            best = (res.fun, res.x)
    return best

def adapted_start(C, i, k, pqeq=False):
    U, V = ranges(C)
    wL, vL = np.linalg.eigh(red(U @ U.conj().T, i, k)); wR, vR = np.linalg.eigh(red(V @ V.conj().T, i, k))
    return np.concatenate([vL[:, 0].real, vL[:, 0].imag] + ([] if pqeq else [vR[:, 0].real, vR[:, 0].imag]))

class MinMax:
    def __init__(self, k, rng, pqeq=False, nrand=1):
        self.k = k; self.rng = rng; self.warm = {}; self.pqeq = pqeq; self.nrand = nrand; self.calls = 0
    def value(self, C, nrand=None):
        k = self.k; nrand = self.nrand if nrand is None else nrand
        dim = 6 if self.pqeq else 12
        out = []
        for i in range(k):
            starts = [adapted_start(C, i, k, self.pqeq)]
            if i in self.warm: starts.append(self.warm[i])
            if self.calls % 5 == 0 or nrand > 1:
                starts += [self.rng.standard_normal(dim) for _ in range(nrand)]
            v, x = inner_best(C, i, k, starts, self.pqeq)
            self.warm[i] = x; out.append((v, x))
        self.calls += 1
        return out

def RandGrad(y, mm, Cof, dCof):
    C = Cof(y)
    k = mm.k
    n2 = np.vdot(C, C).real; WC = Wapply(C, k); r0 = np.vdot(C, WC).real / n2
    Hr = (WC - r0 * C) / n2
    vals = mm.value(C)
    i = int(np.argmin([v for v, x in vals])); v, x = vals[i]
    rr, _, (P, Q, H) = inner_obj(x, C, i, k, mm.pqeq)
    Hp = apply_copy(Q, apply_copy(P, H, i, k, side='L'), i, k, side='R')     # d r'/d conj C  (times 1/2)
    R = rr / r0
    HR = (Hp - R * Hr) / r0
    return R, dCof(y, HR)

if __name__ == '__main__':
    k = int(sys.argv[1]); mode = sys.argv[2]; nrun = int(sys.argv[3]); seed = int(sys.argv[4])
    eps = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-3
    maxit = int(sys.argv[6]) if len(sys.argv) > 6 else 150
    import os
    pqeq = {'0': False, '1': True, 'one': 'one'}[os.environ.get('PQEQ','0')]
    rng = np.random.default_rng(seed); N = 3 ** k
    zs = None
    if mode == 'near':
        zs = np.load(sys.argv[7])
    for run in range(nrun):
        mm = MinMax(k, rng, pqeq)
        if mode == 'free':
            def Cof(y):
                U, V = unpackUV(y, N); return U @ V.conj().T
            def dCof(y, HR):
                U, V = unpackUV(y, N)
                gU = 2 * HR @ V; gV = 2 * HR.conj().T @ U
                g = np.concatenate([gU.ravel(), gV.ravel()]); return np.concatenate([g.real, g.imag])
            y0 = rng.standard_normal(8 * N)
            if len(sys.argv) > 7:      # start from saved C (e.g. a full-support constrained minimiser)
                Cs = np.load(sys.argv[7 + run % (len(sys.argv) - 7)])
                Us, ss, Vhs = np.linalg.svd(Cs)
                y0 = packUV(Us[:, :2] * np.sqrt(ss[:2]), Vhs[:2].conj().T * np.sqrt(ss[:2]))
        else:
            base = zs[run % len(zs)]
            U0, V0 = unpackUV(base, N); s0 = np.linalg.norm(U0); t0 = np.linalg.norm(V0)
            S = np.sqrt(s0 ** 2 + t0 ** 2)
            def Cof(y):
                U1, V1 = unpackUV(y * S / np.linalg.norm(y), N)
                return (U0 + eps * U1) @ (V0 + eps * V1).conj().T
            def dCof(y, HR):
                yn = y * S / np.linalg.norm(y)
                U1, V1 = unpackUV(yn, N)
                gU = 2 * eps * HR @ (V0 + eps * V1); gV = 2 * eps * HR.conj().T @ (U0 + eps * U1)
                g = np.concatenate([gU.ravel(), gV.ravel()]); g = np.concatenate([g.real, g.imag])
                yh = y / np.linalg.norm(y)
                return (S / np.linalg.norm(y)) * (g - yh * (yh @ g))
            y0 = rng.standard_normal(8 * N)
            y0 *= np.sqrt(s0 ** 2 + t0 ** 2) / np.linalg.norm(y0)
        f = lambda y: tuple(-np.array(RandGrad(y, mm, Cof, dCof), dtype=object))
        def fneg(y):
            R, g = RandGrad(y, mm, Cof, dCof); return -R, -g
        R0 = -fneg(y0)[0]
        res = minimize(fneg, y0, jac=True, method='L-BFGS-B', options={'maxiter': maxit})
        C = Cof(res.x); C = C / np.linalg.norm(C); r0 = r(C, k)
        mmv = MinMax(k, rng, pqeq, nrand=8)
        vals = [v for v, x in mmv.value(C, nrand=8)]
        ad = adapted_r(C, k)
        sp = local_spectra(C, k)
        print(f"run {run}: R0={R0:.3f} -> R={-res.fun:.5f} (verified, 8 restarts: {min(vals)/r0:.5f}) r={r0:.3e} "
              f"best/r per copy={np.array2string(np.array(vals)/r0, precision=4)} adapted/r={np.array2string(np.array(ad)/r0, precision=4)}",
              "nu:", ' '.join(f"[{a[1]:.2e},{a[2]:.2e}|{b[1]:.2e},{b[2]:.2e}]" for a, b in sp), flush=True)
        np.save(f'mm_{mode}_k{k}_s{seed}_run{run}_pq{pqeq}.npy', C)
