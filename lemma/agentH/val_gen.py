import numpy as np, sys, itertools
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z
from genloc import *
n = 3
R = Relax(n, verbose=False)
rng = np.random.default_rng(2)
z = rand_z(n, rng); z /= np.linalg.norm(z)
Lf = full_L(R, R.moments_from_z(z))
cr = lambda *s: rng.standard_normal(s) + 1j*rng.standard_normal(s)
K = Factor([cr(3,3), cr(3,3)], cr(3)); Lm = Factor([cr(3,3), cr(3,3)], cr(3))
Kb = Factor(K.mats, K.row, conj=True); Lb = Factor(Lm.mats, Lm.row, conj=True)
H = Factor([cr(3,3), cr(3,3)], cr(3))
terms = [(1.0, K, Lm), (-1.0, Kb, Lb)]
pred = q_localizer(Lf, terms, H)
def app(F, w):
    W = w.reshape([3]*n)
    if F.conj: W = W.conj()
    return np.einsum('ia,jb,c,abc->ij', F.mats[0], F.mats[1], F.row, W).ravel()
def q2(C):
    C4 = C.reshape(3,3,3,3); s = 0
    s += np.linalg.norm(C)**2
    s += -0.5*np.linalg.norm(np.einsum('iaib->ab', C4))**2 - 0.5*np.linalg.norm(np.einsum('aibi->ab', C4))**2
    s += 0.25*abs(np.einsum('iiii->', C4.reshape(3,3,3,3)) if False else np.einsum('abab->', C4))**2
    return s
def haar(r):
    A = r.standard_normal((3, 3)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
r2 = np.random.default_rng(7); acc = 0; N = 40000
perms = list(itertools.permutations(range(n)))
for t in range(N):
    p = perms[t % 6]
    Z = np.transpose(z.reshape([3]*n), p)
    if (t // 6) % 2: Z = Z.conj()
    g = [haar(r2) for _ in range(n)]
    Z = np.einsum('ia,jb,kc,abc->ijk', g[0], g[1], g[2], Z).ravel()
    a, b, ab, bb = app(K, Z), app(Lm, Z), app(Kb, Z), app(Lb, Z)
    C = np.outer(a, b.conj()) - np.outer(ab, bb.conj())
    h = app(H, Z)
    acc += q2(C) * np.linalg.norm(h)**2
print('pred', pred, 'MC', acc/N)
