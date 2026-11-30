"""agentCT library (torch, complex128).
Rank-r operators C = sum_a x_a y_a^dag on (C^3)^{(x)n}, stored as X, Y of shape (r, 3,...,3).
t_J = ||Tr_J C||^2 via reduced matrices:  ||Tr_J C||^2 = sum_ab sum_jk conj(Gx_ab[j,k]) ... (see tJ)."""
import torch, itertools, math
import numpy as np
torch.set_default_dtype(torch.float64)
CD = torch.complex128

def perm_for(J, n):
    return list(J) + [i for i in range(n) if i not in J]

def mat(T, J, n):
    """T: (r,3,..,3) -> (r, 3^|J|, 3^(n-|J|)) with J axes first."""
    p = perm_for(J, n)
    return T.permute([0] + [1 + i for i in p]).reshape(T.shape[0], 3 ** len(J), -1)

def tJ(X, Y, J, n):
    """||Tr_J (sum_a x_a y_a^dag)||^2  (unnormalised)."""
    if len(J) == 0:
        Gx = torch.einsum('ai,bi->ab', X.reshape(X.shape[0], -1).conj(), X.reshape(X.shape[0], -1))
        Gy = torch.einsum('ai,bi->ab', Y.reshape(Y.shape[0], -1).conj(), Y.reshape(Y.shape[0], -1))
        return torch.real(torch.sum(Gx * Gy.T))
    A = mat(X, J, n); B = mat(Y, J, n)
    # Tr_J(x_a y_a^dag)[r,c] = sum_j A_a[j,r] conj(B_a[j,c])
    # <Tr_J(x_a y_a^+), Tr_J(x_b y_b^+)> = sum_{jk} (sum_r conj A_a[j,r] A_b[k,r]) (sum_c B_a[j,c] conj B_b[k,c])
    GA = torch.einsum('ajr,bkr->abjk', A.conj(), A)
    GB = torch.einsum('ajc,bkc->abjk', B, B.conj())
    return torch.real(torch.sum(GA * GB))

def norm2(X, Y):
    return tJ(X, Y, (), None)

def inner(U, V, X, Y):
    """<C, C'> = Tr(C^dag C'), C = sum_b u_b v_b^dag, C' = sum_a x_a y_a^dag."""
    Uf = U.reshape(U.shape[0], -1); Vf = V.reshape(V.shape[0], -1)
    Xf = X.reshape(X.shape[0], -1); Yf = Y.reshape(Y.shape[0], -1)
    a = Uf.conj() @ Xf.T      # [b,a] = <u_b, x_a>
    b = Yf.conj() @ Vf.T      # [a,b] = <y_a, v_b>
    return torch.sum(a * b.T)

def subsets_k(n, k):
    return list(itertools.combinations(range(n), k))

def click_law(X, Y, n):
    """P(K=k), k=0..n, from t_J (exponential in n; use only for n <= 8)."""
    N = norm2(X, Y).item()
    S = np.zeros(n + 1)
    for k in range(n + 1):
        for J in subsets_k(n, k):
            S[k] += (tJ(X, Y, J, n).item() if k else N) / N / 3 ** k
    P = np.array([sum((-1) ** (j - k) * math.comb(j, k) * S[j] for j in range(k, n + 1)) for k in range(n + 1)])
    return P

def ratio(X, Y, n, s):
    N = norm2(X, Y).item(); tot = 0.0
    for k in range(n + 1):
        for J in subsets_k(n, k):
            tot += (-s) ** k * (tJ(X, Y, J, n).item() if k else N)
    return tot / N

def to_c(z):
    return torch.view_as_complex(z)
