import numpy as np, sys
from ycore import *
rng = np.random.default_rng(1)
for k in [1, 2, 3]:
    S = Setup(k); N = S.N
    # check H is the Choi of M
    i, j = 1 % N, 2 % N
    E = np.zeros((N, N)); E[i, j] = 1
    blk = S.H.reshape(N, N, N, N)[i, :, j, :]
    print(k, 'choi ok', np.abs(blk - Mmap(E, k)).max())
    # q(Z) = <vec Z, H vec Z>
    Z = rng.normal(size=(N, N)) + 1j*rng.normal(size=(N, N))
    q1 = np.vdot(Z.reshape(-1), S.H @ Z.reshape(-1)).real
    # direct q via partial traces
    from itertools import combinations
    q2 = 0
    for m in range(k+1):
        for J in combinations(range(k), m):
            T = Z.reshape([d]*(2*k)); kk = k
            keep = [r for r in range(k) if r not in J]
            lab = list(range(2*k))
            for r in J: lab[k+r] = r
            T = np.einsum(T, lab, [r for r in keep] + [k+r for r in keep])
            # einsum with repeated indices: trace over J
            q2 += (-0.5)**m * np.sum(np.abs(T)**2)
    print(k, 'q identity', q1, q2)
    a = rng.normal(size=N) + 1j*rng.normal(size=N)
    o = anchor_objects(S, a)
    D2 = Mmap(np.outer(o['a'], o['a'].conj()), k)
    print(k, 'D=M(aa*)', np.abs(o['D'] - D2).max())
    # interpolation: Psi(a x*) == M(a x*)
    x = rng.normal(size=N) + 1j*rng.normal(size=N)
    X = np.outer(o['a'], x.conj())
    Psi = o['JPsi'].reshape(N, N, N, N)
    PsiX = np.einsum('iojp,ij->op', Psi, X)
    print(k, 'interp', np.abs(PsiX - Mmap(X, k)).max())
    # Q kills a (x) H ?
    Qa = o['Q'].reshape(N, N, N, N)
    WmQ = (S.W - o['Q'])
    v = np.kron(o['a'], rng.normal(size=N))
    print(k, '(W-Q)(a x y)', np.abs(WmQ @ v).max())
    print(k, 'Tr D', np.trace(o['D']).real, 2.5**k)
