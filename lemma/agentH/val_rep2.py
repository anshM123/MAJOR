import numpy as np, sys, itertools
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize, Q_def
from rep2 import *
rng = np.random.default_rng(0)
for n in (2, 3, 4):
    R = Relax2(n)
    z = isotropize(rand_z(n, rng)); x = R.moments_from_z(z)
    print(n, R.norb, 'obj-Q', R.obj @ x - Q_def(z, n), 'min sec', (R.sec @ x).min(), 'iso', x[R.iso], 'norm', x[R.norm])
    res = solve_lp(R); print('   LP min Q', res.fun)
# validate localizer at n=3 by MC
n = 3; R = Relax2(n)
z = rand_z(n, rng); z /= np.linalg.norm(z); x = R.moments_from_z(z); Lf = R.full(x)
cr = lambda *s: rng.standard_normal(s) + 1j*rng.standard_normal(s)
K = F2([cr(3,3), cr(3,3)], cr(3)); L = F2([cr(3,3), cr(3,3)], cr(3), conj=True)
K2 = F2([cr(3,3), cr(3,3)], cr(3)); L2 = F2([cr(3,3), cr(3,3)], cr(3), conj=True)
terms = [(1.0, K, L), (0.7-0.2j, K2, L2)]
pred = q_loc_value(Lf, terms); pred2 = q_loc_row(R, terms) @ x
def app(F, w):
    W = w.reshape([3]*n)
    if F.conj: W = W.conj()
    return np.einsum('ia,jb,c,abc->ij', F.mats[0], F.mats[1], F.row, W).ravel()
def q2(C):
    C4 = C.reshape(3,3,3,3)
    return np.linalg.norm(C)**2 - 0.5*np.linalg.norm(np.einsum('iaib->ab', C4))**2 - 0.5*np.linalg.norm(np.einsum('aibi->ab', C4))**2 + 0.25*abs(np.einsum('abab->', C4))**2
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
    C = sum(s*np.outer(app(a, Z), app(b, Z).conj()) for s, a, b in terms)
    acc += q2(C)
print('pred', pred, pred2, 'MC', acc/N)
