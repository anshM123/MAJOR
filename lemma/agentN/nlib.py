"""Agent N library: the twirl map K_t(X) = sum_J (-t)^|J| Tr_J X (x) I_J on (C^d)^{(x)k},
so that q_k(t,C) = Tr[C^dag K_t(C)] ... (we use q(Z,W) = Tr[Z K_t(W)] = Tr[(Z(x)W) Xi_t])."""
import numpy as np
from itertools import combinations

def Kmap(X, d, k, t):
    """K_t(X) = (x)_i (id - t Tr_i(.) I_i) applied to X (d^k x d^k)."""
    T = X.reshape((d,)*(2*k))
    for i in range(k):
        tr = np.trace(T, axis1=i, axis2=k+i)            # remove axes i, k+i
        tr = np.expand_dims(np.expand_dims(tr, i), k+i)  # put back as size-1
        eye = np.eye(d).reshape([d if a in (i, k+i) else 1 for a in range(2*k)])
        T = T - t * tr * eye
    return T.reshape(d**k, d**k)

def q(C, d, k, t):
    """q_k(t,C) = sum_J (-t)^|J| ||Tr_J C||^2 = Tr[C^dag K_t(C)]."""
    return np.real(np.vdot(C, Kmap(C, d, k, t)))

def q_direct(C, d, k, t):
    T = C.reshape((d,)*(2*k)); s = 0.0
    for r in range(k+1):
        for J in combinations(range(k), r):
            X = T
            for i in sorted(J, reverse=True):
                X = np.trace(X, axis1=i, axis2=X.ndim//2 + i)
            s += (-t)**r * np.sum(np.abs(X)**2)
    return s

def mu(k, t):
    return (1-2*t)*(1-t)**(k-1)

def rand_state(d, k, rng, n=1):
    Z = rng.standard_normal((d**k, n)) + 1j*rng.standard_normal((d**k, n))
    Q, _ = np.linalg.qr(Z); return Q

if __name__ == "__main__":
    rng = np.random.default_rng(0); d, k, t = 3, 3, 0.37
    U = rng.standard_normal((d**k, 2)) + 1j*rng.standard_normal((d**k, 2))
    V = rng.standard_normal((d**k, 2)) + 1j*rng.standard_normal((d**k, 2))
    C = U @ V.conj().T
    print(q(C, d, k, t), q_direct(C, d, k, t))
