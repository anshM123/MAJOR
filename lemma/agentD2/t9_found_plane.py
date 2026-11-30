"""T9: the admissible plane S found at m = 3 (no continuous local stabiliser).
Block forms: k_core on L(S) (two-sided core), k_rem on L(S^perp, S) (remainder), as operators on S (x) conj(.)
(their partial transposes decide separability for 2 x N).  Then adversarial (ii) and q with a free rest R."""
import numpy as np, sys
from d2lib import *
from advlib import adv_min

B = np.load(sys.argv[1] if len(sys.argv) > 1 else 'adm_m3_k2_s1_0_pol.npy')
m = 3; dims = (3,) * m; D = 27
Bp = complement(B)

def reduced_form(Bout, Bin):
    ko, ki = Bout.shape[1], Bin.shape[1]
    K = np.zeros((ko * ki, ko * ki), complex)
    for a in range(ko):
        for c in range(ki):
            Z = np.zeros((ko, ki)); Z[a, c] = 1
            K[:, a * ki + c] = (Bout.conj().T @ Wmap(Bout @ Z @ Bin.conj().T, dims) @ Bin).reshape(-1)
    return (K + K.conj().T) / 2

for name, Bin in [('core L(S,S)', B), ('remainder L(S^perp,S)', Bp)]:
    K = reduced_form(B, Bin)
    ko, ki = B.shape[1], Bin.shape[1]
    KT = K.reshape(ko, ki, ko, ki).transpose(0, 3, 2, 1).reshape(ko * ki, ko * ki)
    print('%-24s eig range [%.5f, %.5f]   partial transpose eig range [%.5f, %.5f]'
          % (name, *np.linalg.eigvalsh(K)[[0, -1]], *np.linalg.eigvalsh(KT)[[0, -1]]))
# full one-sided compression sigma_S on S (x) conj(H_B): separable? (removability test of compression-notes Sec. 10)
K = reduced_form(B, np.eye(D, dtype=complex))
KT = K.reshape(2, D, 2, D).transpose(0, 3, 2, 1).reshape(2 * D, 2 * D)
print('full L(H_B,S) form: eig min %.5f, partial transpose eig min %.5f' % (np.linalg.eigvalsh(K)[0], np.linalg.eigvalsh(KT)[0]))
rng = np.random.default_rng(2)
for r in [0, 1]:
    n = m + r; dd = (3,) * n
    BR = np.kron(np.eye(3 ** r), B); Q = BR @ BR.conj().T
    g = adv_min(BR, dd, Q=Q, c=1.0, nst=6, rng=rng)
    v = adv_min(BR, dd, nst=6, rng=rng)
    vc = adv_min(BR, dd, BC=BR, nst=6, rng=rng)
    print('|R|=%d: min[q(C)-q(CQ)]/|C|^2 = %.3e   min q(C)/|C|^2 = %.3e   two-sided min q/|C|^2 = %.3e' % (r, g, v, vc))
