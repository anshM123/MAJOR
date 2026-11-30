import numpy as np, itertools
def rdm(psi, J, n, d):
    """reduced density matrix on sorted tuple J of psi (shape (d,)*n), returns (d,)*2|J| tensor"""
    T = psi.reshape([d]*n)
    rest = [a for a in range(n) if a not in J]
    A = np.moveaxis(T, list(J)+rest, list(range(n))).reshape(d**len(J), -1)
    return (A @ A.conj().T)
def apply_rdm(R, J, x, n, d):
    """(R_J (x) I) x"""
    T = x.reshape([d]*n); k = len(J)
    rest = [a for a in range(n) if a not in J]
    A = np.moveaxis(T, list(J)+rest, list(range(n))).reshape(d**k, -1)
    B = (R @ A).reshape([d]*n)
    return np.moveaxis(B, list(range(n)), list(J)+rest).ravel()
def pairsJ(n): return list(itertools.combinations(range(n), 2))
def My(y, x, n, d, c3=0.0):
    out = np.zeros_like(x)
    for i in range(n): out += apply_rdm(rdm(y,(i,),n,d),(i,),x,n,d)
    for J in pairsJ(n): out -= apply_rdm(rdm(y,J,n,d),J,x,n,d)
    if c3:
        for J in itertools.combinations(range(n),3): out += c3*apply_rdm(rdm(y,J,n,d),J,x,n,d)
    return out
def val(x, y, n, d):
    x = x/np.linalg.norm(x); y = y/np.linalg.norm(y)
    return np.vdot(x, My(y, x, n, d)).real
def overlaps(x, y, n, d, kmax=None):
    """dict J -> Tr rho^x_J rho^y_J"""
    x = x/np.linalg.norm(x); y = y/np.linalg.norm(y)
    res = {}
    for k in range(0, (kmax or n)+1):
        for J in itertools.combinations(range(n), k):
            if k == 0: res[J] = 1.0; continue
            res[J] = np.trace(rdm(x,J,n,d) @ rdm(y,J,n,d)).real
    return res
def pattern_measure(x, y, n, d):
    """mu(B) via Fourier inversion: mu(B) = 2^-n sum_J (-1)^{|J cap B|} muhat(J)"""
    ov = overlaps(x, y, n, d)
    mu = {}
    for k in range(n+1):
        for B in itertools.combinations(range(n), k):
            Bs = set(B)
            mu[B] = sum((-1)**len(Bs.intersection(J))*v for J, v in ov.items())/2**n
    return mu
