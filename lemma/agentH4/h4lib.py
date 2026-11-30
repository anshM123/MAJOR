"""agentH4 library: Werner form q_{N,s} on (C^3)^{(x)N}, click law, one-site residual pair (B,N)."""
import numpy as np, itertools
d = 3

def W1(X, s, site, N):
    """apply id - s Tr(.) I at one site of an N-site operator X (3^N x 3^N)."""
    T = X.reshape([d]*N*2)
    tr = np.trace(T, axis1=site, axis2=N+site)           # shape [3]*(2N-2)
    tr = np.expand_dims(np.expand_dims(tr, site), N+site)  # broadcast
    I = np.eye(d).reshape([1]*site+[d]+[1]*(N-1-site)+[1]*site+[d]+[1]*(N-1-site))
    return (T - s*tr*I).reshape(X.shape)

def Phi(X, s, N):
    for i in range(N):
        X = W1(X, s, i, N)
    return X

def q(X, s, N):
    return float(np.real(np.vdot(X, Phi(X, s, N))))

def ratio(X, s, N):
    return q(X, s, N)/float(np.real(np.vdot(X, X)))

def ptrace(X, sites, N):
    T = X.reshape([d]*N*2); keep = [i for i in range(N) if i not in sites]
    for k, i in enumerate(sorted(sites, reverse=True)):
        n = T.ndim//2
        T = np.trace(T, axis1=i, axis2=n+i)
    m = len(keep)
    return T.reshape(d**m, d**m)

def click_law(X, N):
    """P(K=k) from ||Tr_J X||^2: P(clicks superset J) = 3^{-|J|}||Tr_J X||^2/||X||^2, Moebius inversion."""
    n2 = np.real(np.vdot(X, X)); S = {}
    for k in range(N+1):
        for J in itertools.combinations(range(N), k):
            Y = ptrace(X, J, N) if k else X
            S[J] = np.real(np.vdot(Y, Y))/n2/3**k
    P = np.zeros(N+1)
    for J, v in S.items():           # P(K=k) = sum_{|J|>=k} (-1)^{|J|-k} C(|J|,k) S_J
        for k in range(len(J)+1):
            from math import comb
            P[k] += (-1)**(len(J)-k)*comb(len(J), k)*v
    return P

def blocks(X, i, N):
    """C_ab = <a|_i X |b>_i as list indexed by 3a+b, each 3^{N-1} square."""
    T = X.reshape([d]*N*2)
    out = []
    for a in range(d):
        for b in range(d):
            Y = np.take(np.take(T, a, axis=i), b, axis=N-1+i)
            out.append(Y.reshape(d**(N-1), d**(N-1)))
    return out

def BN(X, i, N, s=0.5):
    Cs = blocks(X, i, N)
    PC = [Phi(C, s, N-1) if N > 1 else C for C in Cs]
    B = np.array([[np.vdot(Cs[x], PC[y]) for y in range(9)] for x in range(9)])
    Nm = np.array([[np.vdot(Cs[x], Cs[y]) for y in range(9)] for x in range(9)])
    return B, Nm

gam = np.eye(3).reshape(9).astype(complex)   # T = sum_ab gam_ab C_ab

def rank2(N, rng, real=False):
    D = d**N
    f = (lambda *s: rng.standard_normal(s)) if real else (lambda *s: rng.standard_normal(s)+1j*rng.standard_normal(s))
    U, V = f(D, 2), f(D, 2)
    return U @ V.conj().T
