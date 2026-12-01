import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from tube_gen import nearest, apply_W, mu
f = sys.argv[1]; n = int(sys.argv[2]); sd = int(sys.argv[3])
dims = [3] + [sd] * (n - 1)
z = np.load(f); U = z['U']; V = z['V']
C = U @ V.conj().T; C /= np.linalg.norm(C)
d2, cp = nearest(C, dims, None, sweeps=500)
Rm = np.real(np.vdot(C, apply_W(C, dims))) / mu(n)
print("R/mu", Rm, "d", np.sqrt(d2), "ratio", (Rm - 1) / d2, "site", cp[0])
# operator Schmidt rank across site1 | rest
T = C.reshape(3, C.shape[0] // 3, 3, C.shape[0] // 3).transpose(0, 2, 1, 3).reshape(9, -1)
print("op-Schmidt values site1|rest:", np.round(np.linalg.svd(T, compute_uv=False)[:5], 5))
sv = np.linalg.svd(C, compute_uv=False); print("singular values of C:", np.round(sv[:3], 5))
