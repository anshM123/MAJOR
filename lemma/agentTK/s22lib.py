# Core library: rank-2 C = sum_k x_k y_k^dag on (C^d)^n, via X,Y in H (x) E, E = C^2.
# f(K) = Tr rho^X_{K E} rho^Y_{K E} = ||Tr_K C||_F^2 ; f(empty) = ||C||^2.
import torch, itertools, numpy as np
torch.set_default_dtype(torch.float64)
torch.set_num_threads(1)
CD = torch.complex128

def marg(T, keep, n):
    # T: tensor shape (d,)*n + (r,), keep: tuple of site indices; returns rho on keep+E as matrix
    letters = 'abcdefghijklmnopqrstuvw'
    a = letters[:n] + 'z'
    b = ''.join(letters[i] if i not in keep else letters[i].upper() for i in range(n)) + 'Z'
    out = ''.join(letters[i] for i in keep) + 'z' + ''.join(letters[i].upper() for i in keep) + 'Z'
    R = torch.einsum(a + ',' + b + '->' + out, T, T.conj())
    m = int(np.sqrt(R.numel()))
    return R.reshape(m, m)

def fvals(X, Y, n, d, sets):
    TX = X.reshape((d,)*n + (X.shape[-1],)); TY = Y.reshape((d,)*n + (Y.shape[-1],))
    out = []
    for K in sets:
        A = marg(TX, K, n); B = marg(TY, K, n)
        out.append(torch.real(torch.sum(A * B.T)))   # Tr(A B)
    return out

def stats(X, Y, n, d):
    f0 = fvals(X, Y, n, d, [()])[0]
    f1 = fvals(X, Y, n, d, [(i,) for i in range(n)])
    f2 = fvals(X, Y, n, d, list(itertools.combinations(range(n), 2)))
    return f0, sum(f1), sum(f2), f1

def build_C(X, Y):
    return X @ Y.conj().T
