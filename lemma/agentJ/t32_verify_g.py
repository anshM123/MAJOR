"""Independent J-picture check (jlib + D's Q_def) of a qubit-open (a,b) witness."""
import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import Q_def
import jlib
v = np.load(sys.argv[1]); n = int(sys.argv[2]); m = 3 ** n; sh = (3,) * n
p, q, r, t = [v[i * m:(i + 1) * m].reshape(sh) for i in range(4)]
xi, eta = (p + 1j * q).conj(), (r + 1j * t).conj()
x = np.zeros(sh + (3,)); y = np.zeros(sh + (3,))
x[..., 0], x[..., 1] = np.sqrt(2) * xi.real, np.sqrt(2) * xi.imag
y[..., 0], y[..., 1] = np.sqrt(2) * eta.real, np.sqrt(2) * eta.imag
N = n + 1; J = jlib.wedge(x, y, N); nJ = np.sum(J * J)
ws = [jlib.WB] * n
s = jlib.qform(J, N, ws + [(-0.5, 0, 1)]) / nJ; c1 = jlib.qform(J, N, ws + [(0, 1, 0)]) / nJ
u = x / np.linalg.norm(x); w = y - np.sum(u * y) * u; w /= np.linalg.norm(w); z = (u + 1j * w) / np.sqrt(2)
print(f'n={n}: s={s:.6e} c1={c1:.6e}  s/(-c1) = {s / (-c1):.6f}   4Q_def(z)={4 * Q_def(z.ravel(), N):.6e}  q(u^w)={jlib.qform(jlib.wedge(u, w, N), N):.6e}')
