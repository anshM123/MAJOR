"""Adversarial L-BFGS search for split / class statements over frames (torch autograd through the exact g).
usage: python3 -I adv.py n d t mode nrand seed [maxiter] [noise] [cls]
 mode:  true   : AH_tw excess  -g(A)/(2t) - B_t
        lin    : -(g(Phi)+g(R))/(2t) - B_t                  (brief idea (i), linear-minorant split)
        linF   : -g(Phi)/(2t) - B1   (first-order part vs |K|=1 budget)
        linR   : -g(R)/(2t) - B3     (remainder vs |K|>=3 budget)
        tail   : -(sum_m lam^{m-1} g(S_m)) - B_t ,  S_m = sum_{|T|>=m} Q_T  (partial-sum split)
 cls:   gen (all frames) | K1 (u0 = |0>phi, v0 = |0>chi, u1, v1 arbitrary: anchored core site + spectator)
        anch (u0 = v0 = |0^n>, u1, v1 arbitrary)
Seeds: random frames + all structured families (+noise).  Prints max value found (statement refuted iff > 0).
"""
import sys, os, time; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch
from scipy.optimize import minimize
import ovr, twb

def objective(Q, sU, sV, n, t, mode):
    lam = 1 + 2 * t; pc = ovr.popcount(n)
    I = torch.eye(4, dtype=ovr.CT)
    lvl = [Q[torch.tensor(pc == k)].sum(0) for k in range(n + 1)]
    B = ovr.Bt(sU, sV, n, t)
    if mode == 'true':
        return -ovr.gt(ovr.Aop(Q, n, t)) / (2 * t) - B
    if mode == 'tail':
        S = [sum(lvl[k] for k in range(m, n + 1)) for m in range(n + 1)]
        return -sum(lam ** (m - 1) * ovr.gt(S[m]) for m in range(1, n + 1)) - B
    N = sum(k * lvl[k] for k in range(n + 1))
    Phi = 2 * t * (I - Q[0]) + 2 * t * lam * (N - (I - Q[0]))
    r = [lam ** k - 1 - 2 * t - 2 * t * lam * (k - 1) if k >= 1 else 0.0 for k in range(n + 1)]
    R = sum(r[k] * lvl[k] for k in range(3, n + 1)) if n >= 3 else 0 * I
    w1 = np.where(pc == 1, 1.0, 0.0); w3 = np.where((pc % 2 == 1) & (pc >= 3), t ** (pc - 1.0), 0.0)
    sq = torch.sqrt(torch.clamp(sU, min=0) * torch.clamp(sV, min=0) + 1e-300)
    B1 = (torch.tensor(w1) * sq).sum(); B3 = (torch.tensor(w3) * sq).sum()
    if mode == 'schur':
        A = ovr.Aop(Q, n, t); a = A[0, 0].real
        v = A[:, 0]
        Pp = A - torch.outer(v, v.conj()) / a
        Cv = 2 * torch.abs(v[0] * v[3] - v[1] * v[2]) / a
        return -(-Cv - 2 * torch.abs(Pp[1, 2])) / (2 * t) - B
    if mode in ('K1Y', 'K1Yz'):
        pcR = torch.tensor(ovr.popcount(n) - np.array([T & 1 for T in range(1 << n)]))
        AY = ((lam ** pcR - 1.0).to(ovr.CT)[:, None, None] * Q).sum(0)
        AZ = ovr.Aop(Q, n, t) - AY
        if mode == 'K1Y':
            return -(ovr.gt(AY) + ovr.gt(AZ)) / (2 * t) - B
        return -(ovr.gt(AY) - 2 * torch.abs(AZ[1, 2])) / (2 * t) - B
    if mode in ('K1split', 'K1z'):
        lam_w = torch.tensor(lam ** pc - 1.0, dtype=ovr.CT)
        m0 = torch.tensor([(T & 1) == 0 for T in range(1 << n)])
        A0 = (lam_w[m0][:, None, None] * Q[m0]).sum(0); Ap = (lam_w[~m0][:, None, None] * Q[~m0]).sum(0)
        if mode == 'K1split':
            return -(ovr.gt(A0) + ovr.gt(Ap)) / (2 * t) - B
        return -(ovr.gt(A0) - 2 * torch.abs(Ap[1, 2])) / (2 * t) - B
    if mode == 'lin':
        return -(ovr.gt(Phi) + ovr.gt(R)) / (2 * t) - B
    if mode == 'linF':
        return -ovr.gt(Phi) / (2 * t) - B1
    if mode == 'linR':
        return -ovr.gt(R) / (2 * t) - B3
    raise ValueError(mode)

def build(p, n, d, cls):
    D = d ** n
    if cls == 'gen':
        return twb.frame_t(p, n, d)
    z = torch.complex(p[:4 * D], p[4 * D:8 * D]).reshape(4, D)
    if cls == 'anch':
        e0 = torch.zeros(D, dtype=ovr.CT); e0[0] = 1
        u0 = e0; v0 = e0
    elif cls == 'cA':
        u0 = z[0] / torch.linalg.norm(z[0]); v0 = u0
    elif cls == 'K1':
        Dr = D // d
        phi = z[0][:Dr]; chi = z[2][:Dr]
        e0 = torch.zeros(d, dtype=ovr.CT); e0[0] = 1
        u0 = torch.kron(e0, phi / torch.linalg.norm(phi)); v0 = torch.kron(e0, chi / torch.linalg.norm(chi))
    if cls == 'O1':
        Dr = D // d
        e0 = torch.zeros(d, dtype=ovr.CT); e0[0] = 1; e1 = torch.zeros(d, dtype=ovr.CT); e1[1] = 1
        nz = lambda a: a / torch.linalg.norm(a)
        u0 = torch.kron(e0, nz(z[0][:Dr])); u1 = torch.kron(e1, nz(z[1][:Dr]))
        v0 = torch.kron(e0, nz(z[2][:Dr])); v1 = torch.kron(e1, nz(z[3][:Dr]))
        sh = (d,) * n
        return torch.stack([u0, u1]).reshape((2,) + sh), torch.stack([v0, v1]).reshape((2,) + sh)
    u1 = z[1] - torch.vdot(u0, z[1]) * u0; u1 = u1 / torch.linalg.norm(u1)
    v1 = z[3] - torch.vdot(v0, z[3]) * v0; v1 = v1 / torch.linalg.norm(v1)
    sh = (d,) * n
    return torch.stack([u0, u1]).reshape((2,) + sh), torch.stack([v0, v1]).reshape((2,) + sh)

def run(n, d, t, mode, nrand, seed, maxiter=400, noise=0.05, cls='gen'):
    rng = np.random.default_rng(seed); D = d ** n
    def fg(x):
        p = torch.tensor(x, requires_grad=True)
        U, V = build(p, n, d, cls)
        Q, sU, sV = ovr.law_t(U, V, n)
        v = objective(Q, sU, sV, n, t, mode); (-v).backward()
        return -v.item(), np.nan_to_num(p.grad.numpy().copy())
    starts = [('rand%d' % i, rng.standard_normal(8 * D)) for i in range(nrand)]
    for nm, f in ovr.all_families(n, d).items():
        z = np.stack([np.asarray(v, dtype=complex) for v in f]); z = z + noise * (rng.standard_normal(z.shape) + 1j * rng.standard_normal(z.shape))
        starts.append((nm, np.concatenate([z.real.reshape(-1), z.imag.reshape(-1)])))
    best = (-1e9, None, None); t0 = time.time(); allres = []
    for nm, x0 in starts:
        try:
            res = minimize(fg, x0, jac=True, method='L-BFGS-B', options={'maxiter': maxiter})
        except Exception as ex:
            continue
        allres.append((nm, -res.fun))
        if -res.fun > best[0]: best = (-res.fun, res.x, nm)
    top = sorted(allres, key=lambda a: -a[1])[:3]
    print(f'ADV n={n} d={d} t={t:.4f} mode={mode} cls={cls}: max {best[0]:+.4e} (from {best[2]}); top3 '
          f'{[(a, round(b, 6)) for a, b in top]}; {len(allres)} starts, {time.time()-t0:.0f}s', flush=True)
    return best

if __name__ == '__main__':
    a = sys.argv
    n, d, t = int(a[1]), int(a[2]), float(eval(a[3])); mode = a[4]; nrand, seed = int(a[5]), int(a[6])
    maxiter = int(a[7]) if len(a) > 7 else 400; noise = float(a[8]) if len(a) > 8 else 0.05
    cls = a[9] if len(a) > 9 else 'gen'
    b = run(n, d, t, mode, nrand, seed, maxiter, noise, cls)
    if b[1] is not None and b[0] > -1e-6:
        np.save(f'oadv_{mode}_{cls}_n{n}_d{d}.npy', b[1])
