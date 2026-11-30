"""Checks zrlib against the definition of q_N and checks the gradient by finite differences."""
import numpy as np
from zrlib import *
rng = np.random.default_rng(1)
ok = True
for N in (1, 2, 3):
    D = 3 ** N
    for cplx in (False, True):
        X = rng.normal(size=(D, 2)) + (1j * rng.normal(size=(D, 2)) if cplx else 0)
        Xh, _ = orth(X)
        P = Xh @ Xh.conj().T
        f, Y = fw_and_phi(Xh, N, weights_q(N))
        e = abs(f - q_direct(P, N))
        # Phi(P) from definition: q(P) = <P, Phi(P)> = Tr(Xh^* Y)
        e2 = abs(np.trace(Xh.conj().T @ Y) - f)
        ok &= e < 1e-12 and e2 < 1e-12
        print(N, cplx, f, e, e2)
# finite-difference gradient (real)
N = 3; D = 27
w = weights_q(N)
for s in range(N):  # add a strong-balance penalty to test general weights
    w[tuple(r for r in range(N) if r != s)] += 3 * 0.7
fun = make_objective(N, w)
x0 = rng.normal(size=2 * D)
f0, g0 = fun(x0)
d = rng.normal(size=2 * D)
h = 1e-6
fd = (fun(x0 + h * d)[0] - fun(x0 - h * d)[0]) / (2 * h)
print("grad check", fd, g0 @ d, abs(fd - g0 @ d))
ok &= abs(fd - g0 @ d) < 1e-6
# B1 identity: sum_{E != I weight one at s} ||P E P||^2 = 3||Tr_s P||^2 - 2
om = np.exp(2j * np.pi / 3); Xm = np.roll(np.eye(3), 1, 0); Zm = np.diag([1, om, om * om])
X = rng.normal(size=(D, 2)); Xh, _ = orth(X); P = Xh @ Xh.T
tot = 0
for a in range(3):
    for b in range(3):
        if a == b == 0: continue
        E = np.kron(np.linalg.matrix_power(Xm, a) @ np.linalg.matrix_power(Zm, b), np.eye(9))
        tot += np.linalg.norm(P @ E @ P) ** 2
TsP = np.einsum('ijkilm->jklm', P.reshape([3] * 6)).reshape(9, 9)
print("B1 identity", tot, 3 * np.linalg.norm(TsP) ** 2 - 2)
ok &= abs(tot - (3 * np.linalg.norm(TsP) ** 2 - 2)) < 1e-10
print("PASS" if ok else "FAIL")
