"""agentTFP library.  R = z b^dag, T = a v^dag (scales absorbed), C = R+T, D = R-T, on (C^3)^n.
Class TF: Tr_ij(R+T)=0 for all pairs, Tr_J R = Tr_J T = 0 for |J|=3 (hence |J|>=3).
Key quantities (all exact identities, see TFP.md):
  S1 = sum_i ||Tr_i C||^2,  NR = ||R||^2+||T||^2,  t = sum_{i<j}||Tr_ij R||^2,
  S_B = sum_J (-1)^|J| (||Tr_J R||^2 + ||Tr_J T||^2),
  H2(D) = 4t/9,  H1(D) = sum_i ||Tr_i D||^2/3 - 2 H2(D).
  (TF')  H1(D) >= H2(D) - (2/3) S_B   <=>   S1 <= 2 NR.
usage: python tfp.py n mode nstart seed [orth 0/1] [gap]
"""
import sys, torch, itertools, numpy as np
torch.set_default_dtype(torch.float64); torch.set_num_threads(1)
CD = torch.complex128
import os
CLASS = os.environ.get('TFCLASS', 'tf')


def trJ(x, y, J, n):
    """Tr_J (x y^dag), x,y vectors of length 3^n -> matrix on remaining sites."""
    k = len(J)
    TX = torch.movedim(x.reshape((3,) * n), list(J), list(range(k))).reshape(3 ** k, -1)
    TY = torch.movedim(y.reshape((3,) * n), list(J), list(range(k))).reshape(3 ** k, -1)
    return TX.T @ TY.conj()


def n2(M):
    return torch.sum(torch.abs(M) ** 2)


def unpack(p):
    z = torch.complex(p[0, :, 0], p[0, :, 1]); b = torch.complex(p[1, :, 0], p[1, :, 1])
    a = torch.complex(p[2, :, 0], p[2, :, 1]); v = torch.complex(p[3, :, 0], p[3, :, 1])
    return z, b, a, v


def quantities(z, b, a, v, n, full=True):
    pairs = list(itertools.combinations(range(n), 2))
    trip = list(itertools.combinations(range(n), 3))
    NR = n2(z) * n2(b) + n2(a) * n2(v)
    if CLASS == 'tc':   # TC class: C on slice (pairs, triples cancel), no traces of R,T over >=4 sites
        quad = list(itertools.combinations(range(n), 4))
        pen2 = sum(n2(trJ(z, b, J, n) + trJ(a, v, J, n)) for J in pairs + trip)
        pen3 = sum(n2(trJ(z, b, J, n)) + n2(trJ(a, v, J, n)) for J in quad)
    else:
        pen2 = sum(n2(trJ(z, b, J, n) + trJ(a, v, J, n)) for J in pairs)
        pen3 = sum(n2(trJ(z, b, J, n)) + n2(trJ(a, v, J, n)) for J in trip)
    out = dict(NR=NR, pen=(pen2 + pen3) / NR)
    if not full:
        return out
    S1 = 0.; Dl = 0.; r1 = 0.; r2 = 0.
    for i in range(n):
        Ri = trJ(z, b, (i,), n); Ti = trJ(a, v, (i,), n)
        S1 = S1 + n2(Ri + Ti); Dl = Dl + n2(Ri - Ti); r1 = r1 + n2(Ri); r2 = r2 + n2(Ti)
    tR = sum(n2(trJ(z, b, J, n)) for J in pairs); tT = sum(n2(trJ(a, v, J, n)) for J in pairs)
    t = (tR + tT) / 2
    C2 = n2(torch.outer(z, b.conj()) + torch.outer(a, v.conj()))
    SB = NR - r1 - r2 + tR + tT          # valid when triple traces vanish
    H2 = 4 * t / 9
    H1 = Dl / 3 - 2 * H2
    m0 = n2(trJ(z, b, (0,), n) - trJ(a, v, (0,), n)) - sum(n2(trJ(z, b, (0, j), n)) + n2(trJ(a, v, (0, j), n)) for j in range(1, n))
    h3 = sum(n2(trJ(z, b, J, n) - trJ(a, v, J, n)) for J in trip) / 27
    out.update(h3=h3, m0=m0, S1=S1, Delta=Dl, r1=r1, r2=r2, t=t, SB=SB, H1=H1, H2=H2, C2=C2,
               ov=torch.abs(torch.vdot(z, a)) ** 2 / (n2(z) * n2(a)) + torch.abs(torch.vdot(b, v)) ** 2 / (n2(b) * n2(v)),
               s1=torch.sqrt(n2(z) * n2(b)), s2=torch.sqrt(n2(a) * n2(v)))
    return out


def objective(q, mode):
    NR = q['NR']
    if mode == 'rand': return 0. * NR
    if mode == 'tf': return (q['S1'] - 2 * NR) / NR                      # TF' says <= 0
    if mode == 'h': return (q['H2'] - q['H1']) / NR                       # H1>=H2 without S_B ?
    if mode == 'q25': return (0.4 * q['S1'] - q['C2']) / q['C2']          # q_{2/5} >= 0 says <= 0
    if mode == 'v0': return -q['m0'] / NR                                # per-vertex m_0 >= 0 ?
    if mode == 'v2': return (-q['m0'] - 2 * q['SB']) / NR                 # per-vertex m_0 >= -2 S_B ?
    if mode == 'tch3': return (q['S1'] - 2 * NR) / NR - 1e3 * torch.relu(float(os.environ.get('H3MIN', '0.03')) - q['h3'] / NR) ** 2
    if mode == 'vk': return (-q['m0'] - float(os.environ.get('KAPPA', '0.5')) * q['SB']) / NR   # m_0 >= -kappa S_B ?
    if mode == 'sb': return (q['H2'] - q['H1']) / NR - 10 * q['SB'] / NR
    raise ValueError(mode)


def search(n, mode, nstart, seed, orth=True, gap=None, p0=None, eps=0., lams=(10., 1e3, 1e5, 1e7, 1e9), iters=400, verbose=True):
    torch.manual_seed(seed); D = 3 ** n; out = []
    for st in range(nstart):
        p = (torch.randn(4, D, 2) if p0 is None else p0.clone() + eps * torch.randn(4, D, 2))
        p.requires_grad_(True)
        for lam in lams:
            opt = torch.optim.LBFGS([p], max_iter=iters, line_search_fn='strong_wolfe', tolerance_grad=1e-13, tolerance_change=1e-16)
            def closure():
                opt.zero_grad(); z, b, a, v = unpack(p); q = quantities(z, b, a, v, n)
                loss = -objective(q, mode) + lam * q['pen']
                if orth: loss = loss + lam * q['ov']
                if gap is not None: loss = loss + lam * torch.relu(q['s2'] / q['s1'] - gap) ** 2 + lam * torch.relu(q['s1'] / q['s2'] - 1 / gap) ** 2
                # keep scale fixed
                loss = loss + (q['NR'] - 2) ** 2
                loss.backward(); return loss
            try:
                opt.step(closure)
            except Exception as ex:
                print('err', ex); break
        with torch.no_grad():
            z, b, a, v = unpack(p); q = quantities(z, b, a, v, n)
        rec = {k: (float(val) if torch.is_tensor(val) else val) for k, val in q.items()}
        rec['obj'] = float(objective(q, mode)); rec['p'] = p.detach().clone()
        if verbose:
            report(rec, f'[{mode} n={n} seed={seed} st={st} orth={orth} gap={gap}]')
        out.append(rec)
    return out


def report(r, tag=''):
    NR = r['NR']
    print(f"{tag} pen {r['pen']:.1e} ov {r['ov']:.1e} s2/s1 {r['s2']/r['s1']:.4f} | (S1-2NR)/NR {(r['S1']-2*NR)/NR:+.3e}"
          f"  SB/NR {r['SB']/NR:.5f} t/NR {r['t']/NR:.5f} H1/NR {r['H1']/NR:.5f} H2/NR {r['H2']/NR:.5f}"
          f" (H2-H1)/NR {(r['H2']-r['H1'])/NR:+.4f}  q25/C2 {(r['C2']-0.4*r['S1'])/r['C2']:+.4f}", flush=True)


if __name__ == '__main__':
    n, mode, ns, seed = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    orth = bool(int(sys.argv[5])) if len(sys.argv) > 5 else True
    gap = float(sys.argv[6]) if len(sys.argv) > 6 else None
    out = search(n, mode, ns, seed, orth=orth, gap=gap)
    torch.save([o['p'] for o in out], f'pts_{mode}_{n}_{seed}_{int(orth)}_{gap}.pt')
