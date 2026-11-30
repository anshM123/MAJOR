"""Agent D2 library: endpoint form, admissibility functional, helpers.

Operators C on H = C^{d_1} (x) ... (x) C^{d_n} are (D x D) numpy arrays, copy 0 most significant.
  Wmap(C)  = (x)_s W_s (C),  W_s(C) = C - (1/2) Tr_s(C) (x) I_s       (the endpoint superoperator)
  q(C)     = Re <C, Wmap(C)>  = sum_J (-1/2)^{|J|} ||Tr_J C||^2
  b(X, Y)  = <X, Wmap(Y)>     (polarised form, complex)
"""
import numpy as np
import itertools

T_DEF = 0.5


def Wmap(C, dims, t=T_DEF, sites=None):
    n = len(dims)
    D = int(np.prod(dims))
    T = C.reshape(list(dims) + list(dims))
    sites = range(n) if sites is None else sites
    for s in sites:
        tr = np.trace(T, axis1=s, axis2=n + s)          # removes axes s and n+s
        tr = np.expand_dims(np.expand_dims(tr, s), n + s)
        eye_shape = [1] * (2 * n)
        eye_shape[s] = dims[s]
        eye_shape[n + s] = dims[s]
        T = T - t * tr * np.eye(dims[s]).reshape(eye_shape)
    return T.reshape(D, D)


def q(C, dims, t=T_DEF):
    return float(np.real(np.vdot(C, Wmap(C, dims, t))))


def b(X, Y, dims, t=T_DEF):
    return np.vdot(X, Wmap(Y, dims, t))


def q_subsets(C, dims, t=T_DEF):
    """Definition by subsets (slow; for cross-checks)."""
    n = len(dims)
    tot = 0.0
    for r in range(n + 1):
        for J in itertools.combinations(range(n), r):
            tot += (-t) ** r * np.linalg.norm(ptrace(C, dims, J)) ** 2
    return tot


def ptrace(C, dims, J):
    n = len(dims)
    T = C.reshape(list(dims) + list(dims))
    J = sorted(J, reverse=True)
    cur_n = n
    for s in J:
        T = np.trace(T, axis1=s, axis2=cur_n + s)
        cur_n -= 1
    keep = [dims[s] for s in range(n) if s not in J]
    Dk = int(np.prod(keep)) if keep else 1
    return T.reshape(Dk, Dk)


def orth(B):
    Q, _ = np.linalg.qr(B)
    return Q


def complement(B):
    """Orthonormal basis of the orthogonal complement of the column span of B (B orthonormal)."""
    D = B.shape[0]
    P = B @ B.conj().T
    w, V = np.linalg.eigh(np.eye(D) - P)
    return V[:, w > 0.5]


def rand_c(shape, rng):
    return rng.standard_normal(shape) + 1j * rng.standard_normal(shape)


def kron_all(vs):
    out = np.array([1.0 + 0j])
    for v in vs:
        out = np.kron(out, v)
    return out


# ---------------------------------------------------------------------------------------------
# Admissibility (one-sided compressibility) of a block subspace S on m copies.
#   (i)  P_S Wmap(Y) P_S = 0 for every Y with range in S and co-range in S^perp.
# By the factorisation over the rest R (Wmap = W_R (x) W_block, W_R invertible) this is a block-only
# condition.  f(S) = sum over an ONB of L(S^perp, S) of ||P_S Wmap(Y) P_S||^2 (unitarily invariant).
# ---------------------------------------------------------------------------------------------

def admissibility_matrix(B, dims, t=T_DEF):
    """Matrix of Z -> B^* Wmap(B Z Bp^*) B, Z in M_{k, D-k}.  Returns (k*k) x (k*(D-k)) matrix."""
    Bp = complement(B)
    k = B.shape[1]
    kp = Bp.shape[1]
    cols = []
    for a in range(k):
        for c in range(kp):
            Y = np.outer(B[:, a], Bp[:, c].conj())
            M = B.conj().T @ Wmap(Y, dims, t) @ B
            cols.append(M.reshape(-1))
    return np.array(cols).T


def admissibility(B, dims, t=T_DEF):
    """Largest singular value of the (i)-map (0 iff admissible)."""
    B = orth(B)
    if B.shape[1] == B.shape[0]:
        return 0.0
    M = admissibility_matrix(B, dims, t)
    return float(np.linalg.norm(M, 2))


# --- replica form: R_m = (x)_s (I - t F_s) on H (x) H.  (i) <=> (P (x) P^perp) R_m (P (x) P) = 0.

def swap_partial(v, dims, L):
    """v in H (x) H (flat), swap the copies in L between the two replicas."""
    n = len(dims)
    T = v.reshape(list(dims) + list(dims))
    perm = list(range(2 * n))
    for s in L:
        perm[s], perm[n + s] = n + s, s
    return np.transpose(T, perm).reshape(-1)


def Rm_apply(v, dims, t=T_DEF):
    n = len(dims)
    out = np.zeros_like(v)
    for r in range(n + 1):
        for L in itertools.combinations(range(n), r):
            out = out + (-t) ** r * swap_partial(v, dims, L)
    return out
