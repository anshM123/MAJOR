"""SCI (V3) adversarial search by Adam with a re-polished pool of contraction vectors (smoothed max-min).
usage: python3 sci_polish.py n ITERS SEED TL [mode]   mode = sci (ratio) | kap (V4a kappa)"""
import sys, time, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentREM')
from remlib import *
import adv_seeds
n, ITERS, seed, TL = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
mode = sys.argv[5] if len(sys.argv) > 5 else 'sci'
s = s0; rng = np.random.default_rng(seed); torch.manual_seed(seed); t0 = time.time()
K = 12  # pool vectors per site


def alt(A4, B4, xb, steps=2):
    for _ in range(steps):
        Ay = np.einsum('a,abcd,c->bd', xb.conj(), A4, xb); By = np.einsum('a,abcd,c->bd', xb.conj(), B4, xb)
        _, y = gen_min(Ay, By); y /= np.linalg.norm(y)
        Ax = np.einsum('b,abcd,d->ac', y.conj(), A4, y); Bx = np.einsum('b,abcd,d->ac', y.conj(), B4, y)
        _, xb = gen_min(Ax, Bx); xb /= np.linalg.norm(xb)
    return xb, y


def true_val(C, starts=40):
    with torch.no_grad():
        m, per, _ = min_contraction(C, n, s, starts=starts, rng=np.random.default_rng(999))
        Rn = R(C, n, s).item()
    if mode == 'sci': return Rn / ((1 - s) * m), Rn, m
    return (Rn - mu(n)) / ((1 - s) * (m - mu(n - 1))), Rn, m


out = []
seeds = adv_seeds.seeds(n, 30, rng)
import os
extra_seeds = [('file:' + f, *rank2_factors(torch.tensor(np.load(f)))) for f in os.environ.get('SEEDFILES', '').split(',') if f]
ONLY = os.environ.get('ONLY')
pick = extra_seeds + [sd for sd in seeds if sd[0].startswith(('repoCE', 'CEpad', 'zc', 'spinflip'))] + [sd for sd in seeds if sd[0] == 'rand'][:3] + [sd for sd in seeds if sd[0].startswith(('Mn+0.10', 'tilt1'))]
if ONLY: pick = [p for p in pick if p[0].startswith(tuple(ONLY.split(',')))]
for name, Y0, Z0 in pick:
    if time.time() - t0 > TL: break
    P = [t.clone().contiguous().requires_grad_(True) for t in (Y0.real, Y0.imag, Z0.real, Z0.imag)]
    opt = torch.optim.Adam(P, lr=3e-3)
    pool = {i: [] for i in range(n)}
    best = (np.inf, None); tv0 = true_val(from_YZ(Y0, Z0), 10)[0]
    for it in range(ITERS):
        if time.time() - t0 > TL: break
        C = from_YZ(torch.complex(P[0], P[1]), torch.complex(P[2], P[3]))
        C = C / C.abs().pow(2).sum().sqrt()
        vals = []
        for i in range(n):
            A, B = forms(C, n, i, s)
            A4 = A.detach().numpy().reshape(3, 3, 3, 3); B4 = B.detach().numpy().reshape(3, 3, 3, 3)
            new = []
            for xb in pool[i] + [None] * max(0, (K - len(pool[i])) if it % 20 == 0 else 0) + ([None] if it % 5 == 0 else []):
                if xb is None:
                    xb = rng.standard_normal(3) + 1j * rng.standard_normal(3); xb /= np.linalg.norm(xb)
                    xb, y = alt(A4, B4, xb, 30)
                else:
                    xb, y = alt(A4, B4, xb, 2)
                new.append((xb, y))
            uu = [np.kron(xb, y) for xb, y in new]
            U = torch.tensor(np.array(uu))
            num = torch.einsum('ka,ab,kb->k', U.conj(), A, U).real; den = torch.einsum('ka,ab,kb->k', U.conj(), B, U).real
            v = torch.where(den > 1e-9, num / den.clamp(min=1e-9), torch.full_like(num, 1e3))
            order = torch.argsort(v).tolist()
            keep = []
            for k in order:  # dedupe
                if all(abs(abs(np.vdot(uu[k], uu[j])) - 1) > 1e-7 for j in keep): keep.append(k)
                if len(keep) >= K: break
            pool[i] = [new[k][0] for k in keep]
            vals.append(v[keep])
        vals = torch.cat(vals)
        mmin = vals.min().item()
        beta = 2000. / mu(n - 1)
        sm = -torch.logsumexp(-beta * vals, 0) / beta
        Rn = R(C, n, s)
        if mode == 'sci':
            f = Rn / ((1 - s) * sm); cur = Rn.item() / ((1 - s) * mmin)
        else:
            f = (Rn - mu(n)) / ((1 - s) * (sm - mu(n - 1))); cur = (Rn.item() - mu(n)) / ((1 - s) * (mmin - mu(n - 1)))
        if cur < best[0]: best = (cur, C.detach().clone())
        opt.zero_grad(); f.backward(); opt.step()
    tv, Rn, m = true_val(best[1])
    print(f'{mode} n={n} seed={name:10s} start={tv0:.5f} -> pool-best={best[0]:.6f} true={tv:.6f}  R/mu={Rn / mu(n):.4f} m/mu={m / mu(n - 1):.4f} t={time.time() - t0:.0f}s', flush=True)
    out.append((tv, name, best[1]))
    np.save(f'/home/user/MAJOR/lemma/agentREM/P_{mode}_n{n}_{name.replace(":","_").replace("/","_")}_s{seed}.npy', best[1].numpy())
out.sort(key=lambda r: r[0])
print(f'BEST {mode} n={n}: {out[0][0]:.6f} from {out[0][1]}')
np.save(f'/home/user/MAJOR/lemma/agentREM/worstP_{mode}_n{n}_s{seed}.npy', out[0][2].numpy())
