"""Product slices z = a (x) w: check s = 2|w^Tw|^2 * 4Q^-_n(a)/4 ... in the normalisation q(J) for J=-i(P_z-P_zbar):
claim: s(J) = 2 t q^-(a),  c1(J) = 2 (1-t) q^+(a),  t = |w^T w|^2, |w|=1, q^-(a)=q_n(-i(P_a-P_abar)), q^+(a)=q_n(P_a+P_abar)."""
import numpy as np
from qlib import *
rng = np.random.default_rng(4)
for n in [1, 2, 3]:
    a = rng.standard_normal((3,) * n) + 1j * rng.standard_normal((3,) * n)
    w = rng.standard_normal(3) + 1j * rng.standard_normal(3); w /= np.linalg.norm(w)
    z = np.multiply.outer(a, w)
    P = np.multiply.outer(z, z.conj()); J = np.real(-1j * (P - P.conj()))
    s, R = channels(J, n + 1)
    Pa = np.multiply.outer(a, a.conj())
    qm = form(np.real(-1j * (Pa - Pa.conj())), n, None, {}) ; qp = form(np.real(Pa + Pa.conj()), n, None, {})
    t = abs(w @ w) ** 2
    print(n, 's', s, '2t q-', 2 * t * qm / 2, ' c1', 2 * np.trace(R), '2(1-t) q+', 2 * (1 - t) * qp / 2)
