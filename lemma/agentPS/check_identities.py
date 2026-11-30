"""Numerical check of the representation (ps_core docstring) on random real rank-two projectors, N = 2, 3, 4:
A_j = C_j[00], B_j = Tr C_j against direct sums; C_j PSD, real, y-row decoupled; operator MacWilliams
T_m SWAP = 3^{-N} sum_j K_mj T_j; operator shadow sum_j Ks_mj T_j PSD; pure-state enumerators (1,r)^T C_j (1,r)."""
import numpy as np
from ps_core import *
rng = np.random.default_rng(1)
for N in (2, 3, 4):
    d = 3 ** N
    Q, _ = np.linalg.qr(rng.normal(size=(d, 2)))
    a, b = Q[:, 0], Q[:, 1]
    C = brute_C(a, b, N)
    K = kraw(N, 1, 8, 1, -1); Ks = kraw(N, 4, 2, 1, -1)
    T = [T_of_C(c) for c in C]
    err_mw = max(np.abs(T[m] @ SWAP2 - sum(K[m][j] * T[j] for j in range(N + 1)) / 3 ** N).max() for m in range(N + 1))
    min_sh = min(np.linalg.eigvalsh(sum(Ks[m][j] * T[j] for j in range(N + 1))).min() for m in range(N + 1))
    min_choi = min(np.linalg.eigvalsh(c).min() for c in C)
    ydec = max(abs(c[2, [0, 1, 3]]).max() for c in C)
    A = np.array([c[0, 0] for c in C]); B = np.array([np.trace(c) for c in C])
    Bm = 2 / 3 ** N * np.array(K) @ A
    # pure state check: random complex x
    x = rng.normal(size=2) + 1j * rng.normal(size=2); x /= np.linalg.norm(x)
    psi = Q @ x
    rho = np.outer(x, x.conj()); r = np.real([np.trace(rho @ s) for s in SIG])
    Ap = np.array([r @ c @ r for c in C])
    # direct pure enumerator via MacWilliams self-duality check
    err_pure = np.abs(np.array(K) @ Ap / 3 ** N - Ap).max()
    print(f'N={N}: sumA={A.sum():.6f} (3^N/2={d/2}), |B - MacW(A)|={np.abs(B-Bm).max():.1e}, opMacW err={err_mw:.1e}, '
          f'min eig shadow op={min_sh:.3e}, min eig C={min_choi:.2e}, y-coupling={ydec:.1e}, '
          f'pure self-dual err={err_pure:.1e}, sum A^psi={Ap.sum():.4f}')
