import numpy as np, sys
from qlib import *
f = sys.argv[1]; n = int(sys.argv[2]); dold = int(sys.argv[3])
dims = (dold,) * n + (3,); N = n + 1; m = int(np.prod(dims))
p = np.load(f); x = p[:m].reshape(dims); y = p[m:].reshape(dims)
X = np.stack([x.ravel(), y.ravel()]); U, S, Vt = np.linalg.svd(X, full_matrices=False)
u, w = Vt[0].reshape(dims), Vt[1].reshape(dims)
G = np.array([[np.sum(u*u), np.sum(u*w)], [np.sum(u*w), np.sum(w*w)]])
z = (u + 1j * w); z /= np.linalg.norm(z)
print('|z^T z|', abs(np.sum(z * z)))
J = np.multiply.outer(u, w) - np.multiply.outer(w, u); J /= np.sqrt(np.sum(J * J))
s, R = channels(J, N)
print('s', s, 'R eig', np.linalg.eigvalsh(R), 'Q*4', form(J, N, (-0.5, 1, 1)))
# Schmidt spectra of z across each single site and the open site
for s_ in range(N):
    M = np.moveaxis(z, s_, 0).reshape(dims[s_], -1)
    print(' site', s_, 'local spectrum rho_s:', np.round(np.linalg.eigvalsh(M @ M.conj().T), 4),
          ' |rho_s^T-ish| isotropy of reduced:', np.round(np.linalg.svd(M @ M.T, compute_uv=False), 4))
# Schmidt across (old | open)
M = z.reshape(-1, 3); print(' old|open schmidt:', np.round(np.linalg.svd(M, compute_uv=False) ** 2, 4))
