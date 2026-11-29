import numpy as np, sys, itertools
from qlib import *
f = sys.argv[1]; n = int(sys.argv[2]); dims = (2,) * n + (3,); N = n + 1; m = int(np.prod(dims))
p = np.load(f); x = p[:m].reshape(dims); y = p[m:].reshape(dims)
X = np.stack([x.ravel(), y.ravel()]); U, S, Vt = np.linalg.svd(X, full_matrices=False)
u, w = Vt[0].reshape(dims), Vt[1].reshape(dims)
z = u + 1j * w; z /= np.linalg.norm(z)
# open site: find the plane carrying most weight
M = z.reshape(-1, 3); rho = M.T @ M.conj(); ev, O = np.linalg.eigh(np.real(rho + rho.conj()) / 2)
print('open-site real-part spectrum', ev)
zr = np.tensordot(z, O, axes=([n], [0]))  # open coords in eigenbasis (ascending)
a = zr[..., 1:]; b = zr[..., 0]
print('|b|^2 =', np.linalg.norm(b) ** 2)
# local rotations on old qubits to simplify a: diagonalize Re(rho_s)
A = a.copy()
for s in range(n):
    Ms = np.moveaxis(A, s, 0).reshape(2, -1); r = np.real(Ms @ Ms.conj().T); e_, Os = np.linalg.eigh(r)
    A = np.moveaxis(np.tensordot(Os.T, np.moveaxis(A, s, 0), 1), 0, s)
A /= np.linalg.norm(A)
# remove global phase to make largest entry real
k = np.unravel_index(np.argmax(np.abs(A)), A.shape); A *= np.exp(-1j * np.angle(A[k]))
for idx in itertools.product(*[range(t) for t in A.shape]):
    if abs(A[idx]) > 1e-3: print(idx, np.round(A[idx], 4))
