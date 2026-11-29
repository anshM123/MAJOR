#!/usr/bin/env python3
"""Numerical tests of KF2, KF3, TR, GAP, L1, RATIO on compressions of W_t^{(x)k}.
W_t = I - t*Phi on C^3(x)C^3, Phi = |Omega><Omega|, Omega = sum_i |ii>.
Compression: M(p,q) = (p(x)q)^dag W^{(x)k} (p(x)q), p,q 2-dim subspaces of (C^3)^{(x)k}.
Rows and columns are arranged copy by copy: index (r1..rk, c1..ck).
"""
import numpy as np, argparse, json, time, os
from scipy.optimize import minimize

d = 3
HERE = os.path.dirname(os.path.abspath(__file__))

class Setup:
    def __init__(self, k, t):
        self.k, self.t, self.N = k, t, d**k
        Om = np.zeros(d*d)
        for i in range(d):
            Om[i*d+i] = 1.0
        self.W1 = np.eye(d*d) - t*np.outer(Om, Om)   # acts on (row_s, col_s), row-major

    def Wk(self, V):
        """Apply W_t^{(x)k} to an N x N matrix V (rows = first k axes, cols = last k axes)."""
        k = self.k
        T = V.reshape((d,)*(2*k))
        for s in range(k):
            T = np.moveaxis(T, [s, k+s], [0, 1]); sh = T.shape
            T = (self.W1 @ T.reshape(d*d, -1)).reshape(sh)
            T = np.moveaxis(T, [0, 1], [s, k+s])
        return T.reshape(self.N, self.N)

    def gram(self, A, B):
        Cs = [np.outer(A[:, i], B[:, j]) for i in range(2) for j in range(2)]
        WC = [self.Wk(C) for C in Cs]
        M = np.array([[np.vdot(Cs[a], WC[b]) for b in range(4)] for a in range(4)])
        return (M + M.conj().T)/2

    def brute_gram(self, A, B):
        """Reference: build full W^{(x)k} with kron on (r1,c1,r2,c2,...) and permute to (r..,c..)."""
        k, N = self.k, self.N
        W = np.array([[1.0]])
        for _ in range(k):
            W = np.kron(W, self.W1)
        W = W.reshape((d,)*(4*k))  # axes: (r1,c1,r2,c2,...,rk,ck) out and in
        perm = [2*s for s in range(k)] + [2*s+1 for s in range(k)]
        W = W.transpose(perm + [2*k + p for p in perm]).reshape(N*N, N*N)
        Cs = [np.outer(A[:, i], B[:, j]).ravel() for i in range(2) for j in range(2)]
        V = np.array(Cs).T
        M = V.conj().T @ (W @ V)
        return (M + M.conj().T)/2

def orth(x, N):
    z = x[:2*N] + 1j*x[2*N:4*N]
    Q, _ = np.linalg.qr(z.reshape(N, 2))
    return Q

def planes_to_x(A, B):
    N = A.shape[0]
    xa = np.concatenate([A.real.ravel(), A.imag.ravel()])
    xb = np.concatenate([B.real.ravel(), B.imag.ravel()])
    return np.concatenate([xa, xb])

def objective(ev, mode, k):
    c = 2.0**(-k)
    if mode == 'KF2': return ev[0]+ev[1]
    if mode == 'KF3': return ev[0]+ev[1]+ev[2]
    if mode == 'TR':  return ev.sum()
    if mode == 'GAP': return ev[1]
    if mode == 'L1':  return ev[0]
    if mode == 'RATIO':  # min lam1+lam2 subject to lam1 <= 2^-k (penalty)
        return ev[0]+ev[1] + 200.0*max(0.0, ev[0]-c)
    raise ValueError(mode)

# ---------- random / seeded planes ----------
def unit(v): return v/np.linalg.norm(v)

def rand_local_unitary(rng):
    Z = rng.standard_normal((d, d)) + 1j*rng.standard_normal((d, d))
    Q, _ = np.linalg.qr(Z); return Q

def seed_plane(kind, rng, k):
    N = d**k
    if kind == 'generic':
        Z = rng.standard_normal((N, 2)) + 1j*rng.standard_normal((N, 2))
        return np.linalg.qr(Z)[0]
    if kind == 'product':
        vs = []
        for _ in range(2):
            v = np.ones(1, dtype=complex)
            for _s in range(k):
                x = rng.standard_normal(d) + 1j*rng.standard_normal(d)
                v = np.kron(v, unit(x))
            vs.append(v)
        return np.linalg.qr(np.array(vs).T)[0]
    if kind == 'ghz':   # span{|0^k>,|1^k>} conjugated by local unitaries
        U = [rand_local_unitary(rng) for _ in range(k)]
        vs = []
        for j in (0, 1):
            v = np.ones(1, dtype=complex)
            for s in range(k):
                e = np.zeros(d, dtype=complex); e[j] = 1
                v = np.kron(v, U[s] @ e)
            vs.append(v)
        return np.linalg.qr(np.array(vs).T)[0]
    if kind == 'coord':  # two random coordinate vectors, locally rotated
        idx = rng.choice(N, 2, replace=False)
        Ms = np.zeros((N, 2), dtype=complex); Ms[idx[0], 0] = 1; Ms[idx[1], 1] = 1
        Uk = np.ones((1, 1), dtype=complex)
        for s in range(k): Uk = np.kron(Uk, rand_local_unitary(rng))
        return Uk @ Ms
    raise ValueError(kind)

def run_mode(k, t, mode, starts, kinds, seed, maxiter, extra_seeds=()):
    S = Setup(k, t); N = S.N
    rng = np.random.default_rng(seed)
    f = lambda x: objective(np.linalg.eigvalsh(S.gram(orth(x[:4*N], N), orth(x[4*N:], N))), mode, k)
    best = None; log = []
    inits = []
    for (A, B) in extra_seeds:
        inits.append(('extra', planes_to_x(A, B)))
    for i in range(starts):
        kind = kinds[i % len(kinds)]
        A = seed_plane(kind, rng, k); B = seed_plane(kind, rng, k)
        inits.append((kind, planes_to_x(A, B)))
    for kind, x0 in inits:
        t0 = time.time()
        r = minimize(f, x0, method='L-BFGS-B', options={'maxiter': maxiter})
        A = orth(r.x[:4*N], N); B = orth(r.x[4*N:], N)
        ev = np.linalg.eigvalsh(S.gram(A, B))
        val = objective(ev, mode, k)
        feas = None
        if mode == 'RATIO':
            feas = bool(ev[0] <= 2.0**(-k)+1e-7)
            val = ev[0]+ev[1]-2.0**(1-k) if feas else np.nan
        else:
            val = val - (0.0 if mode in ('GAP','L1') else 0.0)
        rec = dict(seed_kind=kind, value=float(val), spec=[float(v) for v in ev],
                   feasible=feas, secs=round(time.time()-t0, 1))
        log.append(rec)
        print(f"  start {len(log)}: kind={kind} value={val:.8f} spec={np.round(ev,5)} {rec['secs']}s", flush=True)
        if mode != 'RATIO' or feas:
            if best is None or val < best[0]:
                best = (val, ev, A, B, kind)
    return best, log

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--k', type=int, required=True)
    ap.add_argument('--t', type=float, default=0.5)
    ap.add_argument('--mode', required=True)
    ap.add_argument('--starts', type=int, default=20)
    ap.add_argument('--maxiter', type=int, default=2000)
    ap.add_argument('--seed', type=int, default=0)
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    kinds = ['generic', 'product', 'ghz', 'coord']
    best, log = run_mode(a.k, a.t, a.mode, a.starts, kinds, a.seed, a.maxiter)
    val, ev, A, B, kind = best
    print(f"k={a.k} t={a.t} mode={a.mode} best={val:.10f} (seed kind {kind}) spec={np.round(ev,8)}")
    name = f"{a.mode}_k{a.k}_t{a.t}{a.tag}"
    json.dump(dict(k=a.k, t=a.t, mode=a.mode, best=float(val), spec=[float(v) for v in ev],
                   runs=log), open(os.path.join(HERE, 'results', name+'.json'), 'w'), indent=1)
    np.savez(os.path.join(HERE, 'results', name+'_min.npz'), A=A, B=B, ev=ev)
