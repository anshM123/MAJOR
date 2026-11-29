"""Independent check of a qubit-old witness using D's definition Q_def on the qutrit embedding:
compute Q_{n+1}(z) and the same quantity with the open-site vector channel removed (weight 0) via jlib."""
import numpy as np, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import Q_def
import jlib
f = sys.argv[1]; n = int(sys.argv[2]); dims = (2,) * n + (3,); N = n + 1; m = int(np.prod(dims))
p = np.load(f); x = p[:m].reshape(dims); y = p[m:].reshape(dims)
X = np.zeros((3,) * N); Y = np.zeros((3,) * N); sl = (slice(0, 2),) * n + (slice(0, 3),)
X[sl] = x; Y[sl] = y
J = jlib.wedge(X, Y, N); nJ = np.sum(J * J)
ws = [jlib.WB] * n
s = jlib.qform(J, N, ws + [(-0.5, 0, 1)]) / nJ; c1 = jlib.qform(J, N, ws + [(0, 1, 0)]) / nJ
# orthonormalise to get isotropic z and compare 4Q_def with s + c1
u = X / np.linalg.norm(X); w = Y - np.sum(u * Y) * u; w /= np.linalg.norm(w)
z = (u + 1j * w) / np.sqrt(2)
Jn = jlib.wedge(u, w, N)
print('s =', s, 'c1 =', c1, '-s/c1 =', -s / c1, '| check 4Q_def =', 4 * Q_def(z.ravel(), N), 'vs (s+c1)*|J|^2 =', jlib.qform(Jn, N))
