# conjecture (M): rho_min(i) <= Tr(KB)/Tr(KN) (= r/(1-3p/2)) + O(p^2), on random C with one low-density site
import numpy as np, h4lib as h
from rhomin import rho_min
rng = np.random.default_rng(2); N = 3; s = 0.5; rows = []
for t in range(40):
    # C = C0 + eps*C1, C0 click-free at site 0 (|0><1| (x) X), C1 generic rank-1; rank <= 2
    X = np.outer(rng.standard_normal(9)+1j*rng.standard_normal(9), rng.standard_normal(9)+1j*rng.standard_normal(9))
    e01 = np.zeros((3, 3)); e01[0, 1] = 1
    a = rng.standard_normal(27)+1j*rng.standard_normal(27); b = rng.standard_normal(27)+1j*rng.standard_normal(27)
    eps = 10**rng.uniform(-2, -0.3)
    C = np.kron(e01, X)/np.linalg.norm(X) + eps*np.outer(a, b.conj())/np.linalg.norm(a)/np.linalg.norm(b)
    B, Nm = h.BN(C, 0, N, s); g = h.gam
    p = np.real(g@Nm@g)/(3*np.real(np.trace(Nm))); K = np.eye(9) - 0.5*np.outer(g, g)
    target = np.real(np.trace(K@B))/np.real(np.trace(K@Nm)); rm = rho_min(B, Nm, rng, 20)
    rows.append((p, rm - target, h.ratio(C, s, N)))
rows.sort()
for p, gap, r in rows[::4]: print("p=%.4f  rho_min - r/(1-3p/2) = %+.3e   gap/p=%+.3f  r=%.3f" % (p, gap, gap/p, r))
print("max gap/p:", max(g/p for p, g, _ in rows))
