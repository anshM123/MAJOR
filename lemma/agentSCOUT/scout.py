"""agentSCOUT core library.
C is a 3^n x 3^n complex matrix of rank <= 2.  s = 2/5, r = 3/5, mu_n = r^n/3.
Reformulation: X = sum_k x_k (x) |k>_L,  Y = sum_k y_k (x) |k>_L with C = sum_k x_k y_k^dag.
"""
import numpy as np, itertools
S = 0.4; R_ = 0.6
def mu(n): return R_**n / 3

# ---------- direct definition ----------
def ptrace(C, n, J):
    """Tr_J C for C a 3^n x 3^n matrix; returns matrix on the remaining sites."""
    T = C.reshape((3,)*(2*n)); rem = n
    for j in sorted(J, reverse=True):
        T = np.trace(T, axis1=j, axis2=rem+j); rem -= 1
    return T.reshape(3**rem, 3**rem)

def q_direct(C, n, s=S):
    tot = 0.0
    for k in range(n+1):
        for J in itertools.combinations(range(n), k):
            M = ptrace(C, n, J); tot += (-s)**k * np.vdot(M, M).real
    return tot

def trnorms(C, n):
    """dict J -> ||Tr_J C||^2"""
    out = {}
    for k in range(n+1):
        for J in itertools.combinations(range(n), k):
            M = ptrace(C, n, J); out[frozenset(J)] = np.vdot(M, M).real
    return out

# ---------- factorisations / gauge ----------
def balanced(C):
    u, s, vh = np.linalg.svd(C)
    X = u[:, :2]*np.sqrt(s[:2]); Y = vh[:2].conj().T*np.sqrt(s[:2])
    return X, Y          # C = X Y^dag, columns x_k, y_k

def from_vecs(xs, ys):
    return sum(np.outer(x, y.conj()) for x, y in zip(xs, ys))

# ---------- two-copy machinery ----------
def apply_site_op(v, n, j, op):
    """v: vector on (C^3)^{(x)n} (x) (C^3)^{(x)n} (copy A sites 0..n-1, copy B sites n..2n-1)
    op: 9x9 acting on (A_j, B_j)."""
    T = v.reshape((3,)*(2*n))
    T = np.moveaxis(T, [j, n+j], [0, 1])
    sh = T.shape
    T = (op @ T.reshape(9, -1)).reshape(sh)
    T = np.moveaxis(T, [0, 1], [j, n+j])
    return T.reshape(-1)

F9 = np.zeros((9, 9))
for a in range(3):
    for b in range(3): F9[3*b+a, 3*a+b] = 1
I9 = np.eye(9); PS9 = (I9+F9)/2; PA9 = (I9-F9)/2

def apply_M(v, n, s=S):
    m = I9 - s*F9
    for j in range(n): v = apply_site_op(v, n, j, m)
    return v

def q_XY(X, Y, n, s=S, conjY=False):
    """<X(x)Y| M (x) F_L |X(x)Y> = sum_kl <x_k y_l|M|x_l y_k>."""
    if conjY: Y = Y.conj()
    tot = 0
    for k in range(2):
        for l in range(2):
            ket = np.kron(X[:, l], Y[:, k]); bra = np.kron(X[:, k], Y[:, l])
            tot += np.vdot(bra, apply_M(ket, n, s))
    return tot

def norm_XY(X, Y, conjY=False):
    if conjY: Y = Y.conj()
    tot = 0
    for k in range(2):
        for l in range(2):
            tot += np.vdot(np.kron(X[:, k], Y[:, l]), np.kron(X[:, l], Y[:, k]))
    return tot

def sector_split(v, n):
    """returns dict T(frozenset) -> component Pi_A^T Pi_S^{T^c} v."""
    comps = {frozenset(): v}
    for j in range(n):
        new = {}
        for T, w in comps.items():
            new[T] = apply_site_op(w, n, j, PS9)
            new[T | {j}] = apply_site_op(w, n, j, PA9)
        comps = new
    return comps

def sector_weights(X, Y, n):
    """w[L][T] for L in 'S','A' (logical swap sector), T subset of sites (antisym sites)."""
    x0, x1 = X[:, 0], X[:, 1]; y0, y1 = Y[:, 0], Y[:, 1]
    Svecs = [np.kron(x0, y0), np.kron(x1, y1), (np.kron(x0, y1)+np.kron(x1, y0))/np.sqrt(2)]
    Avec = (np.kron(x0, y1)-np.kron(x1, y0))/np.sqrt(2)
    wS = {}; wA = {}
    for v in Svecs:
        for T, c in sector_split(v, n).items():
            wS[T] = wS.get(T, 0) + np.vdot(c, c).real
    for T, c in sector_split(Avec, n).items():
        wA[T] = np.vdot(c, c).real
    return wS, wA

def g_from_trnorms(tn, n):
    """g(T) = w_S(T) - w_A(T) (gauge invariant) from ||Tr_J C||^2:
    g(T) = 2^{-n} sum_J (-1)^{|J cap T|} ||Tr_J C||^2."""
    g = {}
    for k in range(n+1):
        for T in itertools.combinations(range(n), k):
            T = frozenset(T)
            g[T] = sum((-1)**len(J & T)*v for J, v in tn.items())/2**n
    return g

def ratio(C, n, s=S):
    return q_direct(C, n, s)/np.vdot(C, C).real/mu(n)

# ---------- basic vectors ----------
def ket(st):
    v = np.zeros(3**len(st), complex); v[int(st, 3)] = 1; return v
def kron_all(vs):
    out = np.array([1.0+0j])
    for v in vs: out = np.kron(out, v)
    return out
def pad(C, m=1):
    E = np.zeros((3, 3)); E[0, 0] = 1
    for _ in range(m): C = np.kron(C, E)
    return C
