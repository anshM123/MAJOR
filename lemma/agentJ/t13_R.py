import numpy as np, sys
from qlib import *
p = np.load(sys.argv[1]); n = int(sys.argv[2]); N = n + 1; dims = (3,) * N; m = 3 ** N
x = p[:m].reshape(dims); y = p[m:].reshape(dims)
J = np.multiply.outer(x, y) - np.multiply.outer(y, x); J /= np.sqrt(np.sum(J * J))
s, R = channels(J, N)
print('s', s, 'R eig', np.linalg.eigvalsh(R), 'check s+2TrR', s + 2 * np.trace(R), form(J, N, (-0.5, 1, 1)))
