"""Spectator Lemma SL_t:  (1-t)/t * e(phi,chi) >= 1 - Bspec(phi,chi)   for unit phi, chi on m sites (dim d).
  e = sum_{Q != 0} t^{|Q|} <phi chi|L_Q|phi chi> = sum_R (1+t)^{m-|R|} (-t)^{|R|} Tr(rho_R rho'_R) - 1
  Bspec = sum_{E even} t^{|E|} sqrt(s_E s'_E),  s_E = <phi phi|Pi_E|phi phi>
Adversarial: maximise  gap = 1 - Bspec - (1-t)/t e.   usage: sl.py m d t nstarts seed
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import twb
torch.set_default_dtype(torch.float64)

def trprod(X, Y, R, m):
    """Tr(rho^X_R rho^Y_R) for unit vectors X, Y reshaped (d,)*m."""
    L = "abcdefghijklmnopqrstuvwxyz"
    a = L[:m]; b = ''.join(L[j].upper() if j in R else L[j] for j in range(m))
    c = ''.join(L[j].upper() if j in R else L[j + 10] for j in range(m)); dd = ''.join(L[j] if j in R else L[j + 10] for j in range(m))
    # sum X[a] X*[b] Y[c] Y*[dd] : rho^X_R[aR, AR] = sum_rest X[aR,r] X*[AR,r]; Tr(rho^X rho^Y) = rho^X[aR,AR] rho^Y[AR,aR]
    return torch.real(torch.einsum(f'{a},{b},{c},{dd}->', X, X.conj(), Y, Y.conj()))

def parts(X, Y, m, t):
    subs = twb.subsets(m)
    TXY = {R: trprod(X, Y, R, m) for R in subs}
    TXX = {R: trprod(X, X, R, m) for R in subs}
    TYY = {R: trprod(Y, Y, R, m) for R in subs}
    e = sum((1 + t) ** (m - len(R)) * (-t) ** len(R) * TXY[R] for R in subs) - 1
    def s(T):
        return {E: 2.0 ** (-m) * sum((-1) ** len(set(R) & set(E)) * T[R] for R in subs) for E in subs}
    sX, sY = s(TXX), s(TYY)
    B = sum(t ** len(E) * twb.sqp(sX[E]) * twb.sqp(sY[E]) for E in subs if len(E) % 2 == 0)
    return e, B, sX, sY

def gap(p, m, d, t):
    D = d ** m
    z = torch.complex(p[:2 * D], p[2 * D:]).reshape(2, D)
    X = (z[0] / torch.linalg.norm(z[0])).reshape((d,) * m); Y = (z[1] / torch.linalg.norm(z[1])).reshape((d,) * m)
    e, B, _, _ = parts(X, Y, m, t)
    return 1 - B - (1 - t) / t * e

def structured(m, d, rng, noise=0.05):
    """seeds (phi, chi) on qubits embedded in d: product vs W / GHZ / Dicke-2 / Bell-pairs, and swapped."""
    from fams import wst, ghz, zeros, Pp, Pm
    from twb import kron
    def emb(x):
        if d == 2: return x
        o = np.zeros((d,) * m, dtype=complex); o[(slice(0, 2),) * m] = x.reshape((2,) * m); return o.reshape(-1)
    import itertools
    D2 = np.zeros(2 ** m, dtype=complex)
    for i, j in itertools.combinations(range(m), 2): D2[(1 << i) | (1 << j)] = 1
    D2 /= np.linalg.norm(D2)
    sts = [zeros(m), wst(m), ghz(m), ghz(m, -1), D2, kron(Pp, zeros(m - 2)), kron(Pm, zeros(m - 2))]
    if m >= 4: sts += [kron(Pp, Pp, zeros(m - 4)), kron(Pm, Pm, zeros(m - 4))]
    out = []
    for a, b in itertools.permutations(range(len(sts)), 2):
        z = np.stack([emb(sts[a]), emb(sts[b])]); z = z + noise * (rng.standard_normal(z.shape) + 1j * rng.standard_normal(z.shape))
        out.append(np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)]))
    return out

def run(m, d, t, nst, seed, verbose=True, struct=True):
    rng = np.random.default_rng(seed); D = d ** m
    def fg(x):
        p = torch.tensor(x, requires_grad=True); v = gap(p, m, d, t); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    best = (-1e9, None)
    starts = []
    for i in range(nst):
        x0 = rng.standard_normal(4 * D)
        if i % 3 == 1:   # near-pure-marginal starts
            x0 = np.zeros(4 * D); x0[0] = 1; x0[D] = 1; x0 += 0.3 * rng.standard_normal(4 * D)
        starts.append(x0)
    if struct: starts += structured(m, d, rng)
    for x0 in starts:
        res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': 2000})
        if -res.fun > best[0]: best = (-res.fun, res.x)
    if verbose: print(f'SL m={m} d={d} t={t:.4f}: max gap {best[0]:+.4e}', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv
    run(int(a[1]), int(a[2]), float(eval(a[3])), int(a[4]), int(a[5]))
