"""u=v reduction: per-site term 2 t_perp - alpha0.alpha1 - C0 C1 == 2 tau - 1 + (C0-C1)^2/2 (any basis), and
   m_j = t_perp - alpha0.alpha1 (any basis);  basis <-> direction q of L."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from fos import *
rng = np.random.default_rng(4); e1 = 0; e2 = 0
for t in range(200):
    U = rand_frame(rng); W, _ = np.linalg.qr(rng.standard_normal((2, 2)) + 1j * rng.standard_normal((2, 2)))
    B = [W[0, 0] * U[0] + W[1, 0] * U[1], W[0, 1] * U[0] + W[1, 1] * U[1]]   # another orthonormal basis of the frame
    psi = psi_from(U)
    for j in range(3):
        R = Rmat(psi, j); a = R[1:, 0]; T = R[1:, 1:]; tau = np.sum(T ** 2); m = tau - a @ a
        def bloch(x):
            X = np.moveaxis(x.reshape(2, 2, 2), j, 0).reshape(2, 4); r = X @ X.conj().T
            return np.array([np.real(np.trace(r @ PA[i])) for i in (1, 2, 3)])
        al0, al1 = bloch(B[0]), bloch(B[1])
        X0 = np.moveaxis(B[0].reshape(2, 2, 2), j, 0).reshape(2, 4); X1 = np.moveaxis(B[1].reshape(2, 2, 2), j, 0).reshape(2, 4)
        tr = X0 @ X1.conj().T     # Tr_rest |u0><u1|
        tperp = sum(abs(np.trace(tr @ PA[i])) ** 2 for i in (1, 2, 3))
        C0 = np.sqrt(max(1 - al0 @ al0, 0)); C1 = np.sqrt(max(1 - al1 @ al1, 0))
        e1 = max(e1, abs(m - (tperp - al0 @ al1)))
        e2 = max(e2, abs((2 * tperp - al0 @ al1 - C0 * C1) - (2 * tau - 1 + (C0 - C1) ** 2 / 2)))
print('max |m - (t_perp - a0.a1)| =', e1, '  max identity error =', e2)
