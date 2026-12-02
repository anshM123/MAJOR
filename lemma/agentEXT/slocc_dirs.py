"""At critical points of r outside the classes (Dicke pairs) and at the class-P maxima (GHZ_m (x) product):
is there an ASCENT direction among the local-SLOCC directions  dU = (sum_j X_j) U,  X_j in gl(d) at site j?
Prints the top eigenvalue of the Hessian of r restricted to the SLOCC directions (> 0 <=> SLOCC ascent).
usage: slocc_dirs.py nmax"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
nmax = int(sys.argv[1]); d = 2
def dicke(n, k):
    v = np.zeros(2 ** n, complex)
    for S in itertools.combinations(range(n), k): v[sum(1 << (n - 1 - j) for j in S)] = 1
    return v / np.linalg.norm(v)
def local_op(X, j, n):
    return np.kron(np.kron(np.eye(d ** j), X), np.eye(d ** (n - j - 1)))
def test(U, n, name):
    D = d ** n; om = om_c1(n)
    x0 = np.concatenate([U.T.real.reshape(-1), U.T.imag.reshape(-1)])
    def rf(x):
        S, S2, Q = SSQ_fast(frame_from(x, D), n, d, om); return -Q / torch.sqrt(S * S2)
    xt = torch.tensor(x0, requires_grad=True); v = rf(xt); g, = torch.autograd.grad(v, xt)
    H = torch.autograd.functional.hessian(rf, torch.tensor(x0)).numpy(); H = (H + H.T) / 2
    cols = []
    for j in range(n):
        for a in range(d):
            for b in range(d):
                for ph in (1, 1j):
                    X = np.zeros((d, d), complex); X[a, b] = ph
                    dZ = (local_op(X, j, n) @ U.T)            # (D, 2)
                    cols.append(np.concatenate([dZ.real.reshape(-1), dZ.imag.reshape(-1)]))
    M = np.array(cols).T
    Hs = M.T @ H @ M; G = M.T @ M
    # generalized eigenproblem on the span (drop null directions)
    w, V = np.linalg.eigh(G); keep = w > 1e-10 * w.max(); B = V[:, keep] / np.sqrt(w[keep])
    ev = np.linalg.eigvalsh(B.T @ Hs @ B)
    wf = np.linalg.eigvalsh(H)
    print(f'{name:22s} r={v.item():+.6f} |grad|={g.norm().item():.1e}  full-Hessian top eig={wf.max():+.4f}  '
          f'SLOCC-restricted top eig={ev.max():+.4f}  (#SLOCC ascent dirs: {(ev > 1e-7).sum()})', flush=True)
for n in range(3, nmax + 1):
    for k in range(1, n):
        for l in range(k + 1, n):
            U = np.stack([dicke(n, k), dicke(n, l)])
            S, S2, Q = SSQ_fast(torch.tensor(U), n, d, om_c1(n))
            if -Q > 0: test(U, n, f'n={n} (D{k},D{l})')
    for m in range(3, n + 1):
        test(ghz_frame(m, n), n, f'n={n} GHZ_{m}(x)0')
