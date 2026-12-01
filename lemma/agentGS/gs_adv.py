"""Two-level adversarial search for GSCI.  Outer: Adam on (Y,Z) minimising R_n/((1-s) softmin_{i,pool} R_{n-1}(piece)).
Inner: per site a pool of K pieces, re-polished every step by alternating exact minimisation (warm start) plus
fresh random restarts every RE steps; final value re-evaluated with 256 inner restarts per site.
usage: python3 gs_adv.py n ITERS SEED TL START STOP     (runs seeds[START:STOP])"""
import sys, time, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentGS')
from gslib import *
import gs_seeds, os
torch.set_num_threads(1)
n, ITERS, seed, TL, a0, a1 = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
s = s0; rng = np.random.default_rng(seed); torch.manual_seed(seed); t0 = time.time()
K, RE = 8, int(os.environ.get('RE', '5')) if 'os' in dir() else 5
import os
if os.environ.get('SEEDFILES'):
    allseeds = [(f.split('/')[-1], *rank2_factors(torch.tensor(np.load(f)))) for f in os.environ['SEEDFILES'].split(',')]
else:
    allseeds = gs_seeds.seeds(n, np.random.default_rng(1000 + n))
LR = float(os.environ.get('LR', '4e-3')); TAG = os.environ.get('TAG', '')
out = []


def refactor(Y, Z):
    C = from_YZ(Y, Z); C = C / C.abs().pow(2).sum().sqrt()
    U, S, Vh = torch.linalg.svd(C)
    return (U[:, :2] * S[:2].sqrt()).contiguous(), (Vh[:2].conj().T * S[:2].sqrt()).contiguous()


def run_seed(name, Y0, Z0):
    global out
    ts = time.time()
    r0 = gsci_eval(*refactor(Y0, Z0), n, s, starts=32, rng=rng, iters=150)[0]
    Y, Z = refactor(Y0, Z0)
    pool = {i: [] for i in range(n)}  # list of (A,B)
    best = (np.inf, Y, Z)
    for it in range(ITERS):
        if it % 50 == 0:
            Y, Z = refactor(Y.detach(), Z.detach())
            P = [t.clone().contiguous().requires_grad_(True) for t in (Y.real, Y.imag, Z.real, Z.imag)]
            opt = torch.optim.Adam(P, lr=LR if it < ITERS // 2 else LR * 0.4)
        Yc = torch.complex(P[0], P[1]); Zc = torch.complex(P[2], P[3])
        Yd, Zd = Yc.detach(), Zc.detach()
        allv = []; mins = []
        for i in range(n):
            Q, TY, TZ, Ys, Zs = qmat(Yd, Zd, n, i, s, tol=1e-6)
            rY, rZ = len(TY), len(TZ); V = TZ @ Zs
            b0 = [V.conj() @ (B @ Zs).T for (A, B) in pool[i]]
            res = rank2_min(Q, rY, rZ, b0=b0 or None, starts=0 if b0 else 16, rng=rng, iters=4 if b0 else 80) if (b0 or True) else []
            if it % RE == 0:
                res += rank2_min(Q, rY, rZ, starts=24, rng=rng, iters=80)
            res.sort(key=lambda r: r[0])
            keep = []
            for v, a, b in res:
                M = a @ b.conj().T; M = M / np.linalg.norm(M)
                if all(abs(np.vdot(M, M2)) < 1 - 1e-6 for (_, M2, _, _) in keep): keep.append((v, M, a, b))
                if len(keep) >= K: break
            pool[i] = [to_AB(a, b, TY, TZ) for (_, _, a, b) in keep]
            mins.append(keep[0][0])
            for (A, B) in pool[i]:
                X = piece(Yc, Zc, n, i, torch.tensor(A), torch.tensor(B))
                allv.append(R(X, n - 1, s))
        vals = torch.stack(allv)
        gmin = min(mins)
        beta = 3000. / mu(n - 1)
        sm = -torch.logsumexp(-beta * vals, 0) / beta
        C = from_YZ(Yc, Zc); Rn = R(C, n, s)
        cur = Rn.item() / ((1 - s) * gmin)
        if it % RE == 0 and cur < best[0]: best = (cur, Yd.clone(), Zd.clone())
        f = Rn / ((1 - s) * sm)
        if not torch.isfinite(f):
            print('  nonfinite f at it', it, 'Rn', Rn.item(), 'sm', sm.item(), flush=True); break
        opt.zero_grad(); f.backward()
        if not all(torch.isfinite(t.grad).all() for t in P):
            print('  nonfinite grad at it', it, flush=True); break
        opt.step()
    rm, rb, Rn, gs, lams, args = gsci_eval(best[1], best[2], n, s, starts=256, rng=np.random.default_rng(7), iters=300)
    print(f'n={n} {name:28s} start={r0:.5f} pool-best={best[0]:.5f} TRUE={rm:.6f}  R/mu={Rn / mu(n):.4f} '
          f'g/mu_(n-1)={np.round(np.array(gs) / mu(n - 1), 4).tolist()} t={time.time() - ts:.0f}s its={it + 1}', flush=True)
    out.append((rm, name, from_YZ(best[1], best[2]).numpy()))
    np.save(f'/home/user/MAJOR/lemma/agentGS/pts/gs_n{n}_{name.replace(":", "_")}_s{seed}{TAG}.npy', out[-1][2])


for name, Y0, Z0 in allseeds[a0:a1]:
    if time.time() - t0 > TL: break
    try:
        run_seed(name, Y0, Z0)
    except Exception as e:
        print('seed', name, 'failed:', repr(e)[:120], flush=True)
out.sort(key=lambda r: r[0])
if out:
    print(f'BEST n={n} [{a0}:{a1}]: {out[0][0]:.6f} from {out[0][1]}')
    np.save(f'/home/user/MAJOR/lemma/agentGS/worst_gs_n{n}_{a0}_{a1}{TAG}.npy', out[0][2])
