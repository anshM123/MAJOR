"""validate rows.py at n=3 against the full Gram computed directly from a random z."""
import sys, itertools, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/home/user/MAJOR/lemma/agentG'); sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
import numpy as np
import rows, sym, rep4
from site4 import build_site
from lib import rand_z
n = 3
lams = [(2, 2, 2), (2, 2, 1), (2, 1, 1), (1, 1, 1)]
R, bases, out = rows.build(n, lams, verbose=False)
DOPS, S, REL, WB = build_site()
Bj = {}
for j in (1, 2):
    m, E, C = WB[j]
    w, V = np.linalg.eigh(E[0][0]); B0 = V[:, w > 0.5]
    Bj[j] = np.stack([E[a][0] @ B0 for a in range(m)])        # (m, 81, 2j+1)
rng = np.random.default_rng(4)
z = rand_z(n, rng); z /= np.linalg.norm(z)
x = R.moments_from_z(z)

def full_gram(z, lam):
    G = 0
    perms = list(itertools.permutations(range(n)))
    for pm in perms:
        Z = np.transpose(z.reshape([3] * n), pm)
        # psi: indices (r, s): build site-major tensor
        psi = np.einsum('abc,def,ghi,jkl->adgjbehkcfil', Z, Z, Z, Z.conj()).reshape([81] * n)
        Phi = psi
        for s in range(n):
            B = Bj[lam[s]]                                  # (m, 81, d)
            Phi = np.tensordot(Phi, B, axes=([0], [1]))     # consumes leading axis, appends (m, d)
        # axes now: (m1,d1,m2,d2,...)
        Phi = np.transpose(Phi, [2 * s for s in range(n)] + [2 * s + 1 for s in range(n)])
        Mtot = np.prod([Bj[j].shape[0] for j in lam])
        Phi = Phi.reshape(Mtot, -1)
        G = G + (Phi.conj() @ Phi.T).real
    return G / len(perms)

for lam in lams:
    G = full_gram(z, lam)
    B = bases[lam]
    errs, nontriv = [], []
    for k in B.kappas:
        for a in range(k['d']):
            Ua = k['U'][:, a, :]
            Gk = Ua.T @ G @ Ua
            if k['triv']:
                L = [r for r in out[lam] if r[0] == k['label']][0]
                iu = np.triu_indices(L[1]); M = np.zeros((L[1], L[1])); M[iu] = L[2] @ x
                M = M + M.T - np.diag(np.diag(M))
                errs.append(np.abs(M - Gk).max())
            else:
                nontriv.append(np.abs(Gk).max())
    # off-diagonal between kappas
    print(lam, 'triv block err %.2e  nontriv max %.2e  |G| %.2e' % (max(errs), max(nontriv), np.abs(G).max()))
