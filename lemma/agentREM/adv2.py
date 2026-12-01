"""Adversarial search for V4 candidates: gsci (logical-site contractions) and dsci (defect SCI).
usage: python3 adv2.py MODE n NSTARTS SEED TL ; objective = LHS - (1-s)*softmin(pool) ; reports ratio LHS/((1-s)min)"""
import sys, time, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentREM')
from extra import *
import adv_seeds
mode, n, NST, seed, TL = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
s = s0; rng = np.random.default_rng(seed); t0 = time.time()


def lhs(Y, Z):
    if mode == 'gsci': return R(from_YZ(Y, Z), n, s)
    Dv, f2 = Dk(Y, Z, n, s); return Dv / f2


def build_pool(Y, Z, starts):
    pool = []
    with torch.no_grad():
        for i in range(n):
            if mode == 'gsci':
                v, (A, B) = gsci_min(Y, Z, n, i, s, starts=starts, rng=rng, want_arg=True)
                pool.append((i, torch.tensor(A), torch.tensor(B), v))
    if mode == 'dsci':
        for i in range(n):
            for st in range(starts):
                P = torch.tensor(rng.standard_normal(12), requires_grad=True)
                opt = torch.optim.LBFGS([P], max_iter=100, line_search_fn='strong_wolfe')
                def cl():
                    opt.zero_grad(); v = dval(Y.detach(), Z.detach(), i, P); v.backward(); return v
                try: opt.step(cl)
                except Exception: pass
                pool.append((i, P.detach().clone(), None, dval(Y.detach(), Z.detach(), i, P).item()))
        pool.sort(key=lambda p: p[3]); pool = pool[:2 * n]
    return pool


def sv6(Y, i):
    return Y.T.reshape(2, *([3] * n)).movedim(i + 1, 1).reshape(6, -1)


def dval(Y, Z, i, P):
    x = torch.complex(P[0:3], P[3:6]); y = torch.complex(P[6:9], P[9:12])
    Yc = torch.einsum('a,iab->ib', x.conj(), sv6(Y, i).reshape(2, 3, -1)).T
    Zc = torch.einsum('a,iab->ib', y.conj(), sv6(Z, i).reshape(2, 3, -1)).T
    Dv, f2 = Dk(Yc, Zc, n - 1, s); return Dv / f2


def pval(Y, Z, p):
    i, A, B, _ = p
    if mode == 'gsci':
        yp = A @ sv6(Y, i); zp = B @ sv6(Z, i)
        return R(yp.T @ zp.conj(), n - 1, s)
    return dval(Y, Z, i, A)


def exact(Y, Z, starts):
    with torch.no_grad():
        L = lhs(Y, Z).item()
    m = min(p[3] for p in build_pool(Y, Z, starts))
    return L / ((1 - s) * m), L, m


res = []
for name, Y0, Z0 in adv_seeds.seeds(n, NST, rng):
    if time.time() - t0 > TL: break
    P = [t.clone().contiguous().requires_grad_(True) for t in (Y0.real, Y0.imag, Z0.real, Z0.imag)]
    YZf = lambda: (torch.complex(P[0], P[1]), torch.complex(P[2], P[3]))
    best = (np.inf,)
    r0 = exact(Y0, Z0, 4)[0]
    for outer in range(25):
        if time.time() - t0 > TL: break
        Y, Z = YZf(); nn = from_YZ(Y, Z).abs().pow(2).sum().sqrt().item()
        with torch.no_grad():
            for k in range(4): P[k] /= nn ** 0.5
        Y, Z = [t.detach() for t in YZf()]
        pool = build_pool(Y, Z, 4)
        L = lhs(Y, Z).item(); m = min(p[3] for p in pool)
        if L / ((1 - s) * m) < best[0]: best = (L / ((1 - s) * m), Y.clone(), Z.clone())
        beta = 400. / max(abs(m), 1e-3)
        opt = torch.optim.LBFGS(P, max_iter=8, line_search_fn='strong_wolfe')
        def cl():
            opt.zero_grad(); Yc, Zc = YZf()
            vals = torch.stack([pval(Yc, Zc, p) for p in pool])
            f = lhs(Yc, Zc) - (1 - s) * (-torch.logsumexp(-beta * vals, 0) / beta)
            f.backward(); return f
        try: opt.step(cl)
        except Exception as e: print('err', e); break
    r, L, m = exact(best[1], best[2], 12)
    print(f'{mode} n={n} seed={name:12s} start={r0:.5f} -> worst={r:.6f}  lhs={L:.5f} min={m:.5f} (min/mu_{{n-1}}={m / mu(n - 1):.4f}) t={time.time() - t0:.0f}s', flush=True)
    res.append((r, name, best[1], best[2]))
res.sort(key=lambda r: r[0])
if res:
    print(f'BEST {mode} n={n}: {res[0][0]:.6f} from {res[0][1]}')
    np.save(f'/home/user/MAJOR/lemma/agentREM/worst_{mode}_n{n}_s{seed}.npy', from_YZ(res[0][2], res[0][3]).numpy())
