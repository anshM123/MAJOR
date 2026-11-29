"""At zero families z = v (x) v' (x) X (X real, possibly entangled, containing the open site), compute s, R."""
import numpy as np
from qlib import *
rng = np.random.default_rng(9)
v = np.array([1, 1j, 0]) / np.sqrt(2)
for N in [3, 4, 5]:
    for trial in range(2):
        O1 = np.linalg.qr(rng.standard_normal((3, 3)))[0]; O2 = np.linalg.qr(rng.standard_normal((3, 3)))[0]
        X = rng.standard_normal((3,) * (N - 2))
        z = np.multiply.outer(np.multiply.outer(O1 @ v, O2 @ v), X)
        P = np.multiply.outer(z, z.conj()); J = np.real(-1j * (P - P.conj())); J /= np.sqrt(np.sum(J * J))
        s, R = channels(J, N)
        print(N, 'open site real-entangled: s =', round(s, 12), ' R eig =', np.round(np.linalg.eigvalsh(R), 12))
    # open site isotropic
    X = rng.standard_normal((3,) * (N - 2))
    z = np.multiply.outer(np.multiply.outer(v, X), v)
    P = np.multiply.outer(z, z.conj()); J = np.real(-1j * (P - P.conj())); J /= np.sqrt(np.sum(J * J))
    s, R = channels(J, N); print(N, 'open site isotropic: s =', round(s, 12), ' R eig =', np.round(np.linalg.eigvalsh(R), 12))
