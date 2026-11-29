"""Spinor lift C^3 = Sym^2 C^2 (magic basis).  Check
   Q(z) = 4^{-n} sum_{T: #single(T) odd} (-1)^{#empty(T)} s_T      (every z, |z| = 1)
   |z^T z|^2 = 4^{-n} sum_T (-1)^{|T|} s_T
where s_T = sum_{Pauli P, supp P = T} <P>^2 on the 2n-qubit lift."""
import numpy as np, itertools
from lib import *

r2 = np.sqrt(2)
e1 = np.array([1, 0, 0, 1]) / r2
e2 = 1j * np.array([1, 0, 0, -1]) / r2
e3 = 1j * np.array([0, 1, 1, 0]) / r2
L = np.stack([e1, e2, e3], axis=1)  # 4x3
Pa = [np.eye(2), np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1, -1])]

def lift(z, n):
    out = np.array([1.0 + 0j])
    Lt = L
    for _ in range(n - 1):
        Lt = np.kron(Lt, L)
    return (Lt @ z) if n > 1 else L @ z

def sector_lengths(psi, N):
    s = {}
    for P in itertools.product(range(4), repeat=N):
        M = np.array([[1.0]])
        for k in P:
            M = np.kron(M, Pa[k])
        val = np.real(np.vdot(psi, M @ psi)) ** 2
        T = tuple(i for i, k in enumerate(P) if k)
        s[T] = s.get(T, 0) + val
    return s

rng = np.random.default_rng(2)
for n in [1, 2, 3]:
    for iso in [False, True]:
        z = rand_z(n, rng); z /= np.linalg.norm(z)
        if iso: z = isotropize(z)
        psi = lift(z, n)
        s = sector_lengths(psi, 2 * n)
        tot = 0; flip = 0
        for T, val in s.items():
            Ts = set(T)
            nsingle = sum(1 for p in range(n) if len(Ts & {2*p, 2*p+1}) == 1)
            nempty = sum(1 for p in range(n) if len(Ts & {2*p, 2*p+1}) == 0)
            if nsingle % 2 == 1:
                tot += (-1) ** nempty * val
            flip += (-1) ** len(T) * val
        print(n, 'iso' if iso else 'gen', 'Q', Q_def(z, n), 'qubit form', tot / 4 ** n,
              '|zTz|^2', abs(z @ z) ** 2, 'flip form', flip / 4 ** n)
