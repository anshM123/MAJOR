"""(O1) for permutation-symmetric qubit states at large m (Dicke basis), with autograd adversarial search.
A symmetric state is c = (c_0..c_m) in the Dicke basis |D^m_k>.  For |R| = r the split
|D^m_k> = sum_j sqrt(C(r,j)C(m-r,k-j)/C(m,k)) |D^r_j>|D^{m-r}_{k-j}> gives M_r (r+1 x m-r+1); every R-dependent
quantity depends on |R| only:  x_r = ||Ma^dag Mb||_F^2,  cross_r = Tr(X_r Y_r^dag), X_r = M_{phi1} M_{phi0}^dag, ...
 e = sum_r C(m,r) c_r x_r - 1,  Z = sum_r C(m,r) c_r cross_r,  pi_k = 2^-m sum_r x_r K_k(r)  (Krawtchouk),
 B = sum_k C(m,k) w_k sqrt(piU_k piV_k).
usage: python3 -I symo1.py m t nrand seed   -> prints max O1 gap found
"""
import sys, time
import numpy as np, torch
from math import comb
from scipy.optimize import minimize
torch.set_default_dtype(torch.float64)


def split_coeffs(m):
    S = []
    for r in range(m + 1):
        A = np.zeros((m + 1, r + 1, m - r + 1))
        for k in range(m + 1):
            for j in range(max(0, k - (m - r)), min(r, k) + 1):
                A[k, j, k - j] = np.sqrt(comb(r, j) * comb(m - r, k - j) / comb(m, k))
        S.append(torch.tensor(A))
    return S


def kraw(m):
    K = np.zeros((m + 1, m + 1))
    for k in range(m + 1):
        for r in range(m + 1):
            K[k, r] = sum((-1) ** i * comb(k, i) * comb(m - k, r - i) for i in range(0, min(k, r) + 1))
    return K


class SymO1:
    def __init__(self, m, t):
        self.m, self.t = m, t
        self.S = split_coeffs(m)
        self.binom = torch.tensor([float(comb(m, r)) for r in range(m + 1)])
        self.cr = torch.tensor([(1 + t) ** (m - r) * (-t) ** r for r in range(m + 1)])
        self.K = torch.tensor(kraw(m)) / 2 ** m
        self.w = torch.tensor([t ** k if k % 2 == 0 else t ** (k - 1) for k in range(m + 1)])

    def M(self, c, r):
        return torch.einsum('k,kjl->jl', c, self.S[r].to(c.dtype))

    def quantities(self, p0, p1, c0, c1):
        m = self.m
        xs = {key: [] for key in ['U', 'V', '00', '11', '01', '10']}
        cross = []
        for r in range(m + 1):
            P0, P1, C0, C1 = [self.M(v, r) for v in (p0, p1, c0, c1)]
            x = lambda A, B: ((A.conj().T @ B).abs() ** 2).sum()
            xs['U'].append(x(P0, P1)); xs['V'].append(x(C0, C1))
            xs['00'].append(x(P0, C0)); xs['11'].append(x(P1, C1)); xs['01'].append(x(P0, C1)); xs['10'].append(x(P1, C0))
            X = P1 @ P0.conj().T; Y = C1 @ C0.conj().T
            cross.append((X * Y.conj()).sum())
        xs = {k: torch.stack(v) for k, v in xs.items()}
        cross = torch.stack(cross)
        wr = self.binom * self.cr
        e = {k: (wr * xs[k]).sum() - 1 for k in ['00', '11', '01', '10']}
        Z = (wr.to(cross.dtype) * cross).sum()
        piU = self.K @ xs['U']; piV = self.K @ xs['V']
        B = (self.binom * self.w * torch.sqrt(torch.clamp(piU, min=0) * torch.clamp(piV, min=0) + 1e-300)).sum()
        t = self.t
        gap = t * Z.abs() - t * B - torch.sqrt(torch.clamp(e['00'], min=0) * torch.clamp(e['11'], min=0) + 1e-300)
        return dict(gap=gap, Z=Z, B=B, e=e, piU=piU, piV=piV)


def unpack(x, m):
    z = torch.complex(x[:4 * (m + 1)], x[4 * (m + 1):]).reshape(4, m + 1)
    return [v / torch.linalg.norm(v) for v in z]


def dicke_vec(m, kind):
    c = np.zeros(m + 1, complex)
    if kind == 'Z': c[0] = 1
    elif kind == 'W': c[1] = 1
    elif kind == 'G': c[0] = c[m] = 1
    elif kind == 'G-': c[0] = 1; c[m] = -1
    elif kind == 'D2': c[2] = 1
    elif kind == '1': c[m] = 1
    elif kind == 'Dh': c[m // 2] = 1
    return c / np.linalg.norm(c)


def run(m, t, nrand, seed, maxiter=500):
    rng = np.random.default_rng(seed)
    Q = SymO1(m, t)
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        v = Q.quantities(*unpack(p, m))['gap']; (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = []
    for i in range(nrand):
        starts.append(('rand%d' % i, rng.standard_normal(8 * (m + 1))))
        z = np.zeros((4, m + 1)); z[:, 0] = 1; eps = [0.05, 0.2, 0.5][i % 3]
        starts.append(('nprod%d' % i, np.concatenate([(z + eps * rng.standard_normal((4, m + 1))).reshape(-1), eps * rng.standard_normal(4 * (m + 1))])))
        # random spin-coherent (product) states, near each other
        def coh(th, ph):
            return np.array([np.sqrt(comb(m, k)) * np.cos(th / 2) ** (m - k) * (np.sin(th / 2) * np.exp(1j * ph)) ** k for k in range(m + 1)])
        th0 = rng.uniform(0, 0.6, 4); ph0 = rng.uniform(0, 2 * np.pi, 4)
        cs = np.stack([coh(a, b) for a, b in zip(th0, ph0)])
        starts.append(('coh%d' % i, np.concatenate([cs.real.reshape(-1), cs.imag.reshape(-1)])))
    combos = [('Z', 'Z', 'W', 'W'), ('Z', 'W', 'Z', 'W'), ('Z', 'W', 'W', 'Z'), ('Z', 'G', 'Z', 'G'), ('Z', 'G-', 'G', 'Z'),
              ('G', 'G-', 'G', 'G-'), ('G', 'G-', 'G-', 'G'), ('W', 'Z', 'Z', 'W'), ('Z', 'D2', 'Z', 'D2'), ('Z', 'W', 'W', 'D2'),
              ('W', 'D2', 'W', 'D2'), ('Z', '1', 'Z', '1'), ('Z', 'Dh', 'Z', 'Dh'), ('Z', 'W', 'G', 'G-')]
    for c in combos:
        for s in range(2):
            vs = np.stack([dicke_vec(m, k) for k in c]) + 0.03 * (s + 1) * (rng.standard_normal((4, m + 1)) + 1j * rng.standard_normal((4, m + 1)))
            starts.append(('-'.join(c) + '~%d' % s, np.concatenate([vs.real.reshape(-1), vs.imag.reshape(-1)])))
    best = (-1e9, None, None); res = []; t0 = time.time()
    for nm, x0 in starts:
        try:
            r = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception:
            continue
        res.append((nm, -r.fun))
        if -r.fun > best[0]: best = (-r.fun, r.x, nm)
    top = sorted(res, key=lambda a: -a[1])[:3]
    print(f'SYM m={m} t={t:.4f}: max O1 gap {best[0]:+.3e} (from {best[2]}); top3 {[(a, float("%.3g" % b)) for a, b in top]}; '
          f'{len(starts)} starts {time.time()-t0:.0f}s', flush=True)
    return best


if __name__ == '__main__':
    a = sys.argv
    m, t, nrand, seed = int(a[1]), float(eval(a[2])), int(a[3]), int(a[4])
    b = run(m, t, nrand, seed)
    if b[0] > 1e-7:
        np.save(f'cx_sym_m{m}.npy', b[1])
