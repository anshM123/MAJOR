"""Partial-trace consequences of Phi_t(C) P_B = 0.

For each nonempty K:  Tr_K( Phi_t(C) P_B ) = 0.  With Phi_t(C) = sum_S (-t)^|S| I_S (x) T_S,
T_S = Tr_S C, and C P_B = C, this is LINEAR in the unknowns (T_S)_{S != empty}:
   T_K + sum_{S != empty} (-t)^|S| Tr_K[(I_S (x) T_S) P_B] = 0.
We build this square linear system K_{B,t} (unknowns treated as independent) and study det in t.
"""
import itertools
import numpy as np
from clib import ptrace_keep

d = 3


def subsets(n):
    out = []
    for r in range(1, n + 1):
        out += list(itertools.combinations(range(n), r))
    return out


def embed(T, n, S):
    """I_S (x) T with T an operator on copies not in S (in increasing order)."""
    rest = [i for i in range(n) if i not in S]
    m = len(rest)
    # build tensor with axes rows (n) cols (n)
    Tt = T.reshape([d] * (2 * m)) if m > 0 else T.reshape(())
    # start with identity factors
    full = np.ones(())
    # construct by einsum: easier loop
    D = d ** n
    out = np.zeros((D, D), dtype=complex)
    for ridx in itertools.product(range(d), repeat=n):
        pass
    # vectorised construction
    shape = [d] * (2 * n)
    letters = 'abcdefghijklmnopqrstuvwxyz'
    rl = letters[:n]; cl = letters[n:2 * n]
    ops = []
    subs = []
    for i in S:
        ops.append(np.eye(d)); subs.append(rl[i] + cl[i])
    if m > 0:
        ops.append(Tt); subs.append(''.join(rl[i] for i in rest) + ''.join(cl[i] for i in rest))
        expr = ','.join(subs) + '->' + rl + cl
        out = np.einsum(expr, *ops)
    else:
        expr = ','.join(subs) + '->' + rl + cl
        out = np.einsum(expr, *ops) * T.reshape(())
    return out.reshape(D, D)


def build_system(PB, n, t):
    """matrix of the linear system in unknowns vec(T_S), S nonempty; eqs indexed by K nonempty."""
    Ss = subsets(n)
    dims = [d ** (n - len(S)) for S in Ss]
    offs = np.cumsum([0] + [x * x for x in dims])
    tot = offs[-1]
    M = np.zeros((tot, tot), dtype=complex)
    for jS, S in enumerate(Ss):
        m = dims[jS]
        for e in range(m * m):
            T = np.zeros(m * m, dtype=complex); T[e] = 1; T = T.reshape(m, m)
            Z = (-t) ** len(S) * embed(T, n, S) @ PB
            for iK, K in enumerate(Ss):
                keep = [i for i in range(n) if i not in K]
                if keep:
                    R = ptrace_keep(Z, n, keep)
                else:
                    R = np.array([[np.trace(Z)]])
                col = offs[jS] + e
                M[offs[iK]:offs[iK + 1], col] += R.ravel()
                if K == S:
                    M[offs[iK] + e, col] += 1.0
    return M, Ss, offs


if __name__ == '__main__':
    import sys
    n = int(sys.argv[1]); seed = int(sys.argv[2])
    rng = np.random.default_rng(seed)
    N = d ** n
    B = rng.standard_normal((N, 2)) + 1j * rng.standard_normal((N, 2))
    V, _ = np.linalg.qr(B)
    PB = V @ V.conj().T
    for t in np.linspace(0.30, 0.60, 31):
        M, Ss, offs = build_system(PB, n, t)
        sv = np.linalg.svd(M, compute_uv=False)
        print(f"t={t:.3f} smin={sv[-1]:.3e} logdet={np.sum(np.log(sv)):.3f}")
