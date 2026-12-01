"""Seed points for the GSCI adversarial search (n = 3, 4). Each seed: (name, Y, Z) with C = Y Z^dag."""
import sys, glob, math, itertools, numpy as np, torch
sys.path.insert(0, '/home/user/MAJOR/lemma/agentGS')
from gslib import *
L = '/home/user/MAJOR/lemma/'


def emb_qubit(Cq, n):
    idx = [int(''.join(map(str, w)), 3) for w in itertools.product([0, 1], repeat=n)]
    C = torch.zeros((3 ** n, 3 ** n), dtype=CD); C[np.ix_(idx, idx)] = Cq
    return C


def rand_qubit(n, rng):
    D = 2 ** n
    Y = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2)); Z = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
    return rank2_factors(emb_qubit(torch.tensor(Y @ Z.conj().T), n))


def noise(Y, Z, eps, rng, n):
    E = rand_YZ(n, rng); sc = (Y.abs().pow(2).sum().sqrt() / E[0].abs().pow(2).sum().sqrt())
    return Y + eps * sc * E[0], Z + eps * sc * E[1]


def fam19(n, t=math.pi / 4):
    e = torch.eye(3, dtype=CD)
    x = math.cos(t) * torch.kron(e[0], e[0]) + math.sin(t) * torch.kron(e[1], e[1])
    Y = torch.stack([kron(e[k], x, *([e[0]] * (n - 3))) for k in range(2)], 1)
    return Y, Y.clone()


def contract_down(Y, Z, n, rng):
    """random site contraction of an (n+1)-site rank-2 point -> n sites"""
    i = rng.integers(n + 1)
    x = rng.standard_normal(3) + 1j * rng.standard_normal(3); y = rng.standard_normal(3) + 1j * rng.standard_normal(3)
    Ys = Y.T.reshape(2, *([3] * (n + 1))).movedim(i + 1, 1).reshape(2, 3, -1)
    Zs = Z.T.reshape(2, *([3] * (n + 1))).movedim(i + 1, 1).reshape(2, 3, -1)
    Yc = torch.einsum('a,kad->dk', torch.tensor(x.conj()), Ys); Zc = torch.einsum('a,kad->dk', torch.tensor(y.conj()), Zs)
    return Yc, Zc


def seeds(n, rng):
    out = []
    for eps in [0.01, 0.03, 0.1, 0.3]:
        Y, Z = Mn_point(n, g=int(rng.integers(n)), rng=rng); out.append(('Mn+%.2f' % eps, *noise(Y, Z, eps, rng, n)))
    for th in [0.3, 0.8, 1.2, math.pi / 2]:
        Y, Z = tilted(n, th); out.append(('tilt%.2f' % th, *noise(Y, Z, 0.02, rng, n)))
    out.append(('fam19', *noise(*fam19(n), 0.02, rng, n)))
    pat = {3: ['P_sci_n3_*', 'worst_sci_n3*', 'worstP_kap_n3*', 'worst_gsci_n3*', 'worst_egs_n3*', 'worst_nc_n3*', 'worst_dsci_n3*'],
           4: ['P_sci_n4_*', 'worst_sci_n4*', 'worst_egs_n4*', 'worst_nc_n4*']}[n]
    for p in pat:
        for f in sorted(glob.glob(L + 'agentREM/' + p + '.npy')):
            out.append(('REM:' + f.split('/')[-1][:-4], *rank2_factors(torch.tensor(np.load(f)))))
    D = torch.load(L + 'agentMID/zc_n%d_s0.5_0.pt' % n, weights_only=False)
    for k in range(min(4, len(D))): out.append(('zc%d' % k, *rank2_factors(D[k]['C'].to(CD))))
    for k in range(3): out.append(('spinflip', *spinflip(n, rng)))
    for k in range(4): out.append(('qubit', *rand_qubit(n, rng)))
    for k in range(4): out.append(('rand', *rand_YZ(n, rng)))
    out.append(('PROBEmin', *rank2_factors(torch.load(L + 'agentPROBE/t1_n%d_s0.4.pt' % n, weights_only=False)['q'].to(CD))))
    mid = torch.load(L + 'agentGS/middle_YZ.pt', weights_only=False)
    m4 = [m for m in mid if m[0].startswith('MID') and m[1] == 4]
    m5 = [m for m in mid if m[0].startswith('MID') and m[1] == 5]
    if n == 3:
        for k in rng.choice(len(m4), 8, replace=False):
            out.append(('mid4c:%d' % k, *contract_down(m4[k][2], m4[k][3], 3, rng)))
        sb = torch.load(L + 'agentMID/sb_n3_0.05_0.pt', weights_only=False).to(CD); out.append(('MIDsb', *rank2_factors(sb)))
        sb = torch.load(L + 'agentMID/sb_n3_0.5_0.pt', weights_only=False).to(CD); out.append(('MIDsb5', *rank2_factors(sb)))
    if n == 4:
        for k in rng.choice(len(m4), 6, replace=False): out.append(('mid4:%d' % k, m4[k][2], m4[k][3]))
        for k in rng.choice(len(m5), 3, replace=False): out.append(('mid5c:%d' % k, *contract_down(m5[k][2], m5[k][3], 4, rng)))
    return [(nm, Y.contiguous().to(CD), Z.contiguous().to(CD)) for nm, Y, Z in out]
