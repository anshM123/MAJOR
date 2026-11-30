"""Exact identity (any plane V, any N):  P_V Phi_N(Pi) P_V = (5/6)^N sum_E (-1/5)^{wt E} (Pi E Pi)(Pi E Pi)^*,
summed over the 9^N Weyl operators E.  Its trace is the dual form of q_N; at a zero allowed by EP_N (an X2-critical
zero) the whole 2 x 2 block vanishes.  For strongly balanced V the weight-one terms vanish.  Checked at N = 2, 3 on
random complex planes and on a strongly balanced real plane (from zr_balanced.py)."""
import itertools, numpy as np
from zrlib import *
om = np.exp(2j * np.pi / 3); Xm = np.roll(np.eye(3), 1, 0); Zm = np.diag([1, om, om * om])
W1 = [np.linalg.matrix_power(Xm, a) @ np.linalg.matrix_power(Zm, b) for a in range(3) for b in range(3)]
rng = np.random.default_rng(5)
ok = True


def test(Xh, N, label):
    global ok
    P = Xh @ Xh.conj().T
    _, Y = fw_and_phi(Xh, N, weights_q(N))
    lhs = Xh.conj().T @ Y                         # block of Phi(P) on V in the basis Xh
    rhs = np.zeros((2, 2), complex); wt1 = np.zeros((2, 2), complex)
    for idx in itertools.product(range(9), repeat=N):
        E = np.array([[1.0 + 0j]])
        for i in idx: E = np.kron(E, W1[i])
        w = sum(1 for i in idx if i != 0)
        A = Xh.conj().T @ E @ Xh                  # (Pi E Pi) in the basis
        term = (5 / 6) ** N * (-1 / 5) ** w * (A @ A.conj().T)
        rhs += term
        if w == 1: wt1 += term
    err = np.abs(lhs - rhs).max()
    ok &= err < 1e-12
    print(f"{label}: |block - Weyl sum| = {err:.1e}; weight-one part norm {np.abs(wt1).max():.1e}; block eigenvalues {np.round(np.linalg.eigvalsh((lhs+lhs.conj().T)/2), 6)}")


for N in (2, 3):
    X = rng.normal(size=(3 ** N, 2)) + 1j * rng.normal(size=(3 ** N, 2))
    test(orth(X)[0], N, f"random complex plane N={N}")
import glob
f = sorted(glob.glob('bal_strong_N3_*.npy'))
if f: test(np.load(f[0]).astype(complex), 3, "strongly balanced real plane N=3")
print("PASS" if ok else "FAIL")
