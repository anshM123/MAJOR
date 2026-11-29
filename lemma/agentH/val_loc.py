import numpy as np, sys, itertools
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize, SA_SB
from loc3 import *
n = 3
R = Relax(n, verbose=False)
rng = np.random.default_rng(1)
z = rand_z(n, rng); z /= np.linalg.norm(z)   # non-isotropic is fine for validating the functional
x = R.moments_from_z(z)
c = np.array([0.7, 0.3j, 0.2]) ; u = np.array([0.3, -0.5 + 0.2j, 0.4j])
B = site_matrix_betas(c)
for sign in (-1, 1):
    F = loc_functional(R, B, sign)
    m = np.einsum('klo,o->kl', F, x)
    pred = np.real(u.conj() @ m.T @ u)   # check which index convention
    pred2 = np.real(u.conj() @ m @ u)
    # direct: Haar O(3) at last site, average over site perms and over z/zbar
    def haar(r):
        A = r.standard_normal((3, 3)); Qm, Rm = np.linalg.qr(A); return Qm * np.sign(np.diag(Rm))
    acc = 0; N = 20000; r2 = np.random.default_rng(5)
    perms = list(itertools.permutations(range(n)))
    for t in range(N):
        g = haar(r2); p = perms[t % len(perms)]
        Z = np.transpose(z.reshape([3]*n), p)
        if (t // len(perms)) % 2: Z = Z.conj()
        Z = np.einsum('...k,lk->...l', Z, g)
        xc = np.einsum('...k,k->...', Z, c).ravel()
        SA, SB = SA_SB(xc, n-1)
        h = np.einsum('...k,k->...', Z, u.conj()).ravel()
        acc += 0.5*(SA + sign*SB) * np.linalg.norm(h)**2
    print(sign, 'pred', pred, pred2, 'MC', acc/N, 'herm err', np.abs(m - m.conj().T).max())
