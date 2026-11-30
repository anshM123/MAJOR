"""T2: G-collapse for the swap group on a two-copy block: S = Sym^2(C^3), Alt^2(C^3).
Compute the Schur-reduced forms k_psi (two-sided, on L(S)) and k_chi (remainder, on L(S^perp, S)),
and test (ii) adversarially with a free rest R."""
import numpy as np, itertools
from scipy.optimize import minimize
from d2lib import *

rng = np.random.default_rng(3)
e = np.eye(3)
F = np.zeros((9, 9))
for i in range(3):
    for j in range(3):
        F[3 * j + i, 3 * i + j] = 1
w, V = np.linalg.eigh(F)
Bsym = V[:, w > 0].astype(complex); Balt = V[:, w < 0].astype(complex)
dims = (3, 3)

def reduced_form(Bout, Bin):
    """k(Z) = Bout^* W(Bout Z Bin^*) Bin restricted as matrix on L(Bin-space, Bout-space); vec row-major."""
    ko, ki = Bout.shape[1], Bin.shape[1]
    K = np.zeros((ko * ki, ko * ki), complex)
    for a in range(ko):
        for c in range(ki):
            Z = np.zeros((ko, ki)); Z[a, c] = 1
            Y = Bout @ Z @ Bin.conj().T
            K[:, a * ki + c] = (Bout.conj().T @ Wmap(Y, dims) @ Bin).reshape(-1)
    return K

for name, Bs, Bp in [('Sym', Bsym, Balt), ('Alt', Balt, Bsym)]:
    print('==== S =', name, 'dim', Bs.shape[1])
    print('admissibility', admissibility(Bs, dims))
    Kpsi = reduced_form(Bs, Bs)
    ev = np.linalg.eigvalsh((Kpsi + Kpsi.conj().T) / 2)
    print('k_psi (two-sided, on L(S)) eigenvalues:', np.round(np.unique(np.round(ev, 8)), 6))
    Kchi = reduced_form(Bs, Bp)
    ev = np.linalg.eigvalsh((Kchi + Kchi.conj().T) / 2)
    print('k_chi (remainder, on L(S^perp,S)) eigenvalues:', np.round(np.unique(np.round(ev, 8)), 6))
    # partial transpose test of k_chi viewed on S (x) conj(S^perp)
    ko, ki = Bs.shape[1], Bp.shape[1]
    KT = Kchi.reshape(ko, ki, ko, ki).transpose(0, 3, 2, 1).reshape(ko * ki, ko * ki)
    print('k_chi partial transpose min eig:', np.linalg.eigvalsh((KT + KT.conj().T) / 2).min())

# (ii) adversarial: Y rank 2, range in H_R (x) S, co-range in H_R (x) S^perp; R = r free qutrits in front
def adv_ii(Bs, Bp, r, nst=6):
    DR = 3 ** r
    dd = (3,) * r + dims
    BS = np.kron(np.eye(DR), Bs); BP = np.kron(np.eye(DR), Bp)
    ks, kp = BS.shape[1], BP.shape[1]
    def unpack(x):
        z = x[:len(x) // 2] + 1j * x[len(x) // 2:]
        U = z[:ks * 2].reshape(ks, 2); Vv = z[ks * 2:].reshape(kp, 2)
        return BS @ U @ (BP @ Vv).conj().T
    def f(x):
        Y = unpack(x)
        return q(Y, dd) / np.linalg.norm(Y) ** 2
    best = np.inf
    for s in range(nst):
        x0 = rng.standard_normal(2 * 2 * (ks + kp))
        res = minimize(f, x0, method='L-BFGS-B', options={'maxiter': 3000})
        best = min(best, res.fun)
    return best

for name, Bs, Bp in [('Sym', Bsym, Balt), ('Alt', Balt, Bsym)]:
    for r in [0, 1]:
        print('(ii) min q(Y)/|Y|^2, S=%s, |R|=%d: %.5f' % (name, r, adv_ii(Bs, Bp, r)))
