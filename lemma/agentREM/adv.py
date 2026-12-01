"""Adversarial search for the one-site removal variants.
usage: python3 adv.py MODE n NSTARTS SEED
MODE: sci   ratio R_n / ((1-s) m(C)), m = min_{i,x,y} R_{n-1}(<x|_i C|y>_i)       (V3 = SCI; V1,V2 imply it)
      egs   best-site ratio q_n/((1-s) S_i)                                            (V2a, Z=(1-s)I)
      nc    best-site ratio R_n/((1-s) N_i/(|C|^2-|T_i|^2/3))                          (V2b, Z = c*no-click Q)
      kap   (R_n - mu_n)/((1-s)(m(C) - mu_{n-1}))                                      (V4a, SCI_kappa)
Everything minimised; reports worst value with an independent many-start re-evaluation of m(C)."""
import sys, time, math, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentREM')
from remlib import *

mode, n, NST, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
s = s0
rng = np.random.default_rng(seed)
torch.manual_seed(seed)
TL = float(sys.argv[5]) if len(sys.argv) > 5 else 300.  # seconds budget
t0 = time.time()


def seeds():
    out = []
    # M_n + noise (G at site 0 and site 1), tilted spectator + noise, spin-flip, random, stored points
    for eps in [0.02, 0.1, 0.3]:
        Y, Z = Mn_point(n, g=0, rng=rng); out.append(('Mn+%.2f' % eps, Y + eps * rand_YZ(n, rng)[0] / 3 ** (n / 2), Z + eps * rand_YZ(n, rng)[1] / 3 ** (n / 2)))
    for th in [0.4, 1.0]:
        Y, Z = tilted(n, th); E = rand_YZ(n, rng); out.append(('tilt%.1f' % th, Y + 0.05 * E[0] / 3 ** (n / 2), Z + 0.05 * E[1] / 3 ** (n / 2)))
    Y, Z = spinflip(n, rng); out.append(('spinflip', Y, Z))
    for k in range(2): out.append(('rand', *rand_YZ(n, rng)))
    if n == 3:
        C = torch.tensor(np.load('/home/user/anshm123/werner-npt-research/contraction-notes/data/sci_counterexample_n3.npy'))
        out.append(('repoCE', *rank2_factors(C)))
    if n in (3, 4):
        D = torch.load('/home/user/MAJOR/lemma/agentMID/zc_n%d_s0.5_0.pt' % n, weights_only=False)
        for k in range(2): out.append(('zc%d' % k, *rank2_factors(D[k]['C'].to(CD))))
    if n == 4:
        C3 = torch.tensor(np.load('/home/user/anshm123/werner-npt-research/contraction-notes/data/sci_counterexample_n3.npy'))
        Y3, Z3 = [t.contiguous() for t in rank2_factors(C3)]; e0 = torch.eye(3, dtype=CD)[0]
        for k in range(2):
            E = rand_YZ(4, rng)
            out.insert(0, ('CEpad%d' % k, torch.kron(Y3, e0[:, None]) + 0.01 * k * E[0] / 9, torch.kron(Z3, e0[:, None]) + 0.01 * k * E[1] / 9))
        X = np.load('/home/user/MAJOR/lemma/agentIND/min_M5_rand1_0.npy')  # real 243x2, M=5 balanced minimiser
        v = rng.standard_normal(3); v /= np.linalg.norm(v)
        Xc = np.einsum('a,ajk->jk', v, X.reshape(3, 81, 2))
        out.append(('IND5contr', torch.tensor(Xc, dtype=CD), torch.tensor(Xc, dtype=CD)))
    if n == 2:
        C = torch.tensor(np.load('/home/user/anshm123/werner-npt-research/contraction-notes/data/sci_counterexample_n3.npy'))
        v = rng.standard_normal(3) + 0j; v /= np.linalg.norm(v)
        out.append(('repoCEcontr', *rank2_factors(contract(C, 3, 0, torch.tensor(v), torch.tensor(v)))))
    return out[:NST] if NST < len(out) else out + [('rand', *rand_YZ(n, rng)) for _ in range(NST - len(out))]


def softmin(v, beta):
    return -torch.logsumexp(-beta * v, 0) / beta


def pool_vals(C, pool):
    return torch.stack([R(contract(C, n, i, torch.tensor(x), torch.tensor(y)), n - 1, s) for (i, x, y, _) in pool])


def prune(pool, per_site=4):
    out = []
    for i in range(n):
        P = sorted([p for p in pool if p[0] == i], key=lambda p: p[3])
        kept = []
        for p in P:
            if all(abs(abs(np.vdot(p[1], k[1])) * abs(np.vdot(p[2], k[2])) - 1) > 1e-6 for k in kept): kept.append(p)
            if len(kept) >= per_site: break
        out += kept
    return out


def objective(C, pool, beta):
    if mode == 'sci':
        return R(C, n, s) / ((1 - s) * softmin(pool_vals(C, pool), beta))
    if mode == 'kap':
        m = softmin(pool_vals(C, pool), beta)
        return (R(C, n, s) - mu(n)) / ((1 - s) * (m - mu(n - 1)))
    rs = torch.stack(egs_ratios(C, n, s) if mode == 'egs' else noclick_ratios(C, n, s)).real
    return torch.logsumexp(beta * rs, 0) / beta  # smooth max over sites (>= max)


def exact_eval(C, starts=40):
    with torch.no_grad():
        if mode in ('sci', 'kap'):
            m, per, _ = min_contraction(C, n, s, starts=starts, rng=np.random.default_rng(12345))
            Rn = R(C, n, s).item()
            val = Rn / ((1 - s) * m) if mode == 'sci' else (Rn - mu(n)) / ((1 - s) * (m - mu(n - 1)))
            return val, dict(Rn_over_mu=Rn / mu(n), m_over_mu=m / mu(n - 1), per=[p / mu(n - 1) for p in per])
        rs = [r.real.item() for r in (egs_ratios(C, n, s) if mode == 'egs' else noclick_ratios(C, n, s))]
        return max(rs), dict(per=rs, Rn_over_mu=R(C, n, s).item() / mu(n))


results = []
for name, Y0, Z0 in seeds():
    if time.time() - t0 > TL: break
    P = [t.clone().contiguous().requires_grad_(True) for t in (Y0.real, Y0.imag, Z0.real, Z0.imag)]
    YZ = lambda: from_YZ(torch.complex(P[0], P[1]), torch.complex(P[2], P[3]))
    beta = 400. / mu(n - 1) if mode in ('sci', 'kap') else 400.
    pool = None
    pm = mode in ('sci', 'kap')
    bestC, bestv = None, np.inf
    for outer in range(70 if pm else 3):
        if time.time() - t0 > TL: break
        C = YZ().detach()
        C = C / C.abs().pow(2).sum().sqrt()
        v, _ = exact_eval(C, 8)
        if v < bestv: bestv, bestC = v, C.clone()
        if mode in ('sci', 'kap'):
            _, _, newp = min_contraction(C, n, s, starts=3, rng=rng)
            if pool is not None:  # warm starts: re-polish old pool vectors at the new C
                with torch.no_grad():
                    for (i, x, y, v) in pool:
                        A, B = forms(C, n, i, s)
                        val, res = prod_min(A.numpy(), B.numpy(), 0, rng, init=[x.conj()])
                        newp.append((i, res[0][1].conj(), res[0][2], val))
            pool = prune(newp)
        opt = torch.optim.LBFGS(P, lr=0.5, max_iter=4 if pm else 100, line_search_fn='strong_wolfe')

        def closure():
            opt.zero_grad()
            f = objective(YZ(), pool, beta)
            f.backward(); return f
        try:
            opt.step(closure)
        except Exception as e:
            print('opt err', e); break
    C = YZ().detach(); C = C / C.abs().pow(2).sum().sqrt()
    v, _ = exact_eval(C, 8)
    if v < bestv: bestv, bestC = v, C.clone()
    C = bestC
    val, info = exact_eval(C)
    v0, _ = exact_eval(from_YZ(Y0, Z0) / from_YZ(Y0, Z0).abs().pow(2).sum().sqrt(), 12)
    sv = torch.linalg.svdvals(C)[:3].numpy()
    print(f'{mode} n={n} seed={name:12s} start={v0:.5f} -> worst={val:.6f}  ' +
          '  '.join(f'{k}={np.round(v, 4)}' for k, v in info.items()) + f'  sv={np.round(sv, 4)}  t={time.time() - t0:.0f}s', flush=True)
    results.append((val, name, C))
results.sort(key=lambda r: r[0])
if results:
    val, name, C = results[0]
    print(f'BEST {mode} n={n}: {val:.6f} from {name}')
    np.save(f'/home/user/MAJOR/lemma/agentREM/worst_{mode}_n{n}_s{seed}.npy', C.numpy())
