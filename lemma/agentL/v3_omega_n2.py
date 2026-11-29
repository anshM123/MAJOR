"""Independent numerical check of Lemma 2 (n=1, exact ints) and Lemma 4 at n=1,2 for Faisal's L,M (d=8):
G(z) = [[C_n(uu*), C_n(zu*)],[C_n(uz*), C_n(zz*)]] >= 0 (equivalent to Omega_{v,w} >= 0 with v=z)."""
import numpy as np
from omega1 import Cn
d = 8; p = (5, -3, 18, 37)
u1 = np.eye(d).reshape(-1)
F = np.eye(d*d).reshape(d, d, d, d).transpose(0, 1, 3, 2).reshape(d*d, d*d)
R1 = Cn(np.outer(u1, u1), d, 1, *p)
print("Lemma 2 (n=1): C(uu^T) == 37(23I-3F):", np.array_equal(R1, 37*(23*np.eye(64) - 3*F)))
u2 = np.kron(u1, u1); rng = np.random.default_rng(0)
zs = {'random real': rng.normal(size=d**4),
      '|01>|23>': np.kron(np.eye(64)[1], np.eye(64)[2*8+3]),
      '|01> (x) u': np.kron(np.eye(64)[1], u1)}
for name, z in zs.items():
    z = z/np.linalg.norm(z)
    G = np.block([[Cn(np.outer(u2, u2), d, 2, *p), Cn(np.outer(z, u2), d, 2, *p)],
                  [Cn(np.outer(u2, z), d, 2, *p), Cn(np.outer(z, z), d, 2, *p)]])
    print("n=2", name, "min eig G/max:", np.linalg.eigvalsh((G+G.T)/2)[0]/np.abs(G).max(), flush=True)
