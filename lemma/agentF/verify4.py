"""Independent numerical checks of the exact n = 4 certificate.
(1) For random isotropic unit z: Q_4(z) == sum_k <N_k Z_k N_k^T, G_k(x_sym(z))>  (to rounding).
(2) G_k(x_sym(z)) equals the S_4-averaged Gram matrix of the explicit vectors ((x)_s M_{t_s})(z (x) z (x) zbar),
    computed directly from z (no orbit bookkeeping), for several blocks and random (non-isotropic) z."""
import numpy as np, pickle, itertools, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize, Q_def
import exact4_cert as E
from exact4 import FAM

cert = pickle.load(open('exact4_certificate.pkl', 'rb'))
Ys = []
for b, Z in zip(E.blocks, cert['Z']):
    Nf = np.array([[float(v) for v in r] for r in b['Nq']])
    Zf = np.array([[float(v) for v in r] for r in Z])
    Ys.append(Nf @ Zf @ Nf.T)
rng = np.random.default_rng(11)
print('(1) certificate value vs Q on random isotropic z:')
for trial in range(4):
    z = isotropize(rand_z(4, rng))
    x = E.R.moments_from_z(z)
    val = sum(np.sum(Y * (E.X.blocks[b['k']][3] @ x)) for b, Y in zip(E.blocks, Ys))
    print('   Q = %.12f   certificate = %.12f   diff %.1e' % (Q_def(z, 4), val, Q_def(z, 4) - val))

print('(2) orbit-form Gram vs explicit vector Gram (random non-isotropic z):')


def explicit_gram(z, lam, tuples, B):
    n = 4
    acc = 0
    for p in itertools.permutations(range(n)):
        Z = np.transpose(z.reshape([3] * n), p)
        psi = np.einsum('abcd,efgh,ijkl->aeibfjcgkdhl', Z, Z, Z.conj()).reshape([27] * n)
        vecs = []
        for t in tuples:
            v = psi
            for s in range(n):
                v = np.tensordot(FAM[t[s]], v, axes=([1], [s]))
                v = np.moveaxis(v, 0, s)
            vecs.append(v.ravel())
        V = np.array(vecs)
        acc = acc + (V.conj() @ V.T).real
    return B.T @ (acc / 24) @ B


z = rand_z(4, rng); z /= np.linalg.norm(z)
x = E.R.moments_from_z(z)
for k in [0, 5, 14, 20, 24]:
    lam, tuples, B, G = E.X.blocks[k]
    Ge = explicit_gram(z, lam, tuples, B)
    Go = G @ x
    print('   block %s size %d: max |orbit - explicit| = %.2e, min eig %.2e' % (
        lam, G.shape[0], np.abs(Ge - Go).max(), np.linalg.eigvalsh(0.5 * (Go + Go.T)).min()))
