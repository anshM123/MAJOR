"""Check the two-copy identity (all rank-2 C = sum_c u_c v_c^dag):
   q_n(C) = sum_{c,c'} <u_c (x) v_c' | Wt | u_c' (x) v_c>,  Wt = (x)_j (I - s Swap_j)   (Swap_j swaps site j of copy 1 and copy 2),
hence  q = <Phi_s, Wt Phi_s>_(3 sym vectors) - <Phi_a, Wt Phi_a>,  Phi_a = (u0 (x) v1 - u1 (x) v0)/sqrt2,
and Wt >= r^n = 3 mu_n."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentTUBE'))
import numpy as np
import tube_core as tc
s = 0.4
rng = np.random.default_rng(5)
for n in (1, 2, 3):
    D = 3 ** n
    U = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
    V = rng.standard_normal((D, 2)) + 1j * rng.standard_normal((D, 2))
    C = U @ V.conj().T
    # Wt on (C^3)^n (x) (C^3)^n, apply via tensor reshapes
    def Wt(vec):
        X = vec.reshape((3,) * (2 * n))
        for j in range(n):
            Xs = np.swapaxes(X, j, n + j)
            X = X - s * Xs
        return X.reshape(-1)
    tot = 0
    for c in range(2):
        for c2 in range(2):
            a = np.kron(U[:, c], V[:, c2]); b = np.kron(U[:, c2], V[:, c])
            tot += np.vdot(a, Wt(b))
    pa = (np.kron(U[:, 0], V[:, 1]) - np.kron(U[:, 1], V[:, 0])) / np.sqrt(2)
    syms = [np.kron(U[:, 0], V[:, 0]), np.kron(U[:, 1], V[:, 1]), (np.kron(U[:, 0], V[:, 1]) + np.kron(U[:, 1], V[:, 0])) / np.sqrt(2)]
    alt = sum(np.vdot(v, Wt(v)) for v in syms) - np.vdot(pa, Wt(pa))
    print(n, tc.q(C, n), tot.real, alt.real)
