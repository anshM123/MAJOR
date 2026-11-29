"""Stage 2: exact moments of known zeros of Q_4 (Gaussian-integer, unnormalised) and the kernels they force on any
degree-6 certificate (complementary slackness): Y_k G_k(x(z0)) = 0.
Zero families (D.md 1d): w = e0 + i e1;  w^{(x)4};  w (x) w (x) X (X real on 2 sites);  GHZ3 (x) w,
GHZ3 = e000 + i e111; plus their site permutations (moments are S_4-averaged anyway)."""
import numpy as np, itertools, pickle, sys
from exact4 import Exact

rng = np.random.default_rng(5)
w = np.array([1, 1j, 0])
e = np.eye(3)


def kron(*vs):
    out = np.ones(1, complex)
    for v in vs:
        out = np.kron(out, v)
    return out


def zeros_list():
    Z = [('w^4', kron(w, w, w, w))]
    for t in range(12):
        X = rng.integers(-2, 3, size=9).astype(float)
        Z.append(('w w X', kron(w, w, X)))
    g3 = kron(e[0], e[0], e[0]) + 1j * kron(e[1], e[1], e[1])
    Z.append(('GHZ3 w', kron(g3, w)))
    # rotated GHZ3 in other real orthogonal bases is O(3)-equivalent: same moments.
    return Z


def moments_int(X, z):
    x = X.R.moments_from_z(z) * 24  # S_4 sum
    xr = np.round(x)
    assert np.abs(x - xr).max() < 1e-6, np.abs(x - xr).max()
    return xr


if __name__ == '__main__':
    X = Exact(4)
    st = pickle.load(open('exact4_stage1.pkl', 'rb'))
    Ys = st['Ys']
    Zs = zeros_list()
    xs = []
    for name, z in Zs:
        x = moments_int(X, z)
        xs.append((name, x))
        print('%-8s Q*|z|^2*24 = %+.3e   (norm moment %g)' % (name, X.R.obj @ x, x[X.R.norm_orb]))
    print('block: size, rank of zero-forced range, numerical dual rank (eigs > 1e-4 max)')
    ker = []
    for k, (lam, tuples, B, G) in enumerate(X.blocks):
        S = sum(G @ (x / x[X.R.norm_orb]) for name, x in xs)
        S = 0.5 * (S + S.T)
        ev = np.linalg.eigvalsh(S)
        rk = (ev > 1e-9).sum()
        evY = np.linalg.eigvalsh(Ys[k])
        rkY = (evY > 1e-5).sum()
        print('  %s %3d  zero-range %3d  -> free dual dim %3d ; numeric dual rank %3d  %s' % (
            lam, G.shape[0], rk, G.shape[0] - rk, rkY, '' if G.shape[0] - rk >= rkY else '  <-- CONFLICT'))
        ker.append(S)
    pickle.dump({'xs': xs}, open('exact4_zeros.pkl', 'wb'))
