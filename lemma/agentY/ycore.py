"""Core objects for Xiong's strong-completion SDP (Zenodo 24627728, Sec. 2-3).
Conventions follow Xiong exactly: input-first Choi H = J(M) = sum |i><j| (x) M(|i><j|),
W = H^tau (tau = partial transpose on the full input), anchor block A_a = conj(a) (x) I_N,
D_a = A_a^* H A_a, J(Psi_a) = H A_a D_a^{-1} A_a^* H, Q_a = J(Psi_a)^tau.
Strong completion K = Psi_a + G, J(G) = C >= 0 with C (conj(a) (x) H) = 0, and
  upper  B = W - Q_a - C^tau >= 0   (automatically kills a (x) H),
  lower  W + Q_a + C^tau >= 0.
"""
import numpy as np

d = 3

def site_choi(lam=0.5):
    Om = np.zeros(d*d); Om[[i*d+i for i in range(d)]] = 1.0
    return np.eye(d*d) - lam*np.outer(Om, Om)        # indices (i,o),(j,o')

def build_H(k, lam=0.5):
    h = site_choi(lam)
    H = np.ones((1, 1))
    for _ in range(k):
        H = np.kron(H, h)
    # current order (i1 o1 i2 o2 ...); permute to (i1..ik o1..ok)
    sh = [d]*(2*k)
    T = H.reshape(sh + sh)
    perm = [2*r for r in range(k)] + [2*r+1 for r in range(k)]
    T = T.transpose(perm + [2*k + p for p in perm])
    N = d**k
    return T.reshape(N*N, N*N)

def pt(X, N):
    """partial transpose on the input factor (first N)."""
    T = X.reshape(N, N, N, N)
    return T.transpose(2, 1, 0, 3).reshape(N*N, N*N)

class Setup:
    def __init__(self, k):
        self.k = k; self.N = d**k
        self.H = build_H(k)
        self.W = pt(self.H, self.N)

def anchor_objects(S, a):
    """Return dict with Q_a, D_a, frames."""
    N = S.N
    a = np.asarray(a, dtype=complex); a = a/np.linalg.norm(a)
    I = np.eye(N)
    A = np.kron(a.conj().reshape(N, 1), I)            # N^2 x N
    HA = S.H @ A
    D = A.conj().T @ HA
    JPsi = HA @ np.linalg.solve(D, HA.conj().T)
    JPsi = (JPsi + JPsi.conj().T)/2
    Q = pt(JPsi, N)
    # orthonormal complement of a (for the upper kernel) and of conj(a) (for C support)
    Uf = np.linalg.svd(a.reshape(N, 1), full_matrices=True)[0]
    Vp = Uf[:, 1:]                                     # spans a^perp
    Vbp = Vp.conj()                                    # spans conj(a)^perp
    return dict(a=a, D=D, JPsi=JPsi, Q=Q, Vp=Vp, Vbp=Vbp)

def Mmap(X, k):
    """M = Lambda^{(x)k} applied to N x N matrix X (direct, via partial traces)."""
    T = X.reshape([d]*(2*k))
    for r in range(k):
        # apply Lambda on site r: Tr_r(X) (x) I - X/2
        tr = np.trace(T, axis1=r, axis2=k+r)          # removes axes r and k+r
        tr = np.expand_dims(np.expand_dims(tr, r), k+r)
        eye = np.eye(d).reshape([d if (s == r or s == k+r) else 1 for s in range(2*k)])
        T = tr*eye - 0.5*T
    N = d**k
    return T.reshape(N, N)
