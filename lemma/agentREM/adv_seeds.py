import numpy as np, torch
from remlib import *

def seeds(n, NST, rng):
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


