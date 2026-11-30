"""T8: canonical form of an admissible plane: rotate each copy to the eigenbasis of its marginal, then
choose a basis of S diagonalising <.|Z_0|.> and print the large coefficients."""
import numpy as np, sys
from d2lib import *
B = np.load(sys.argv[1]); m = 3; dims = (3,)*m
P = B @ B.conj().T
Us = []
for s in range(m):
    J = [i for i in range(m) if i != s]
    w, U = np.linalg.eigh(ptrace(P, dims, J)); Us.append(U); print('copy', s, 'marginal eigenvalues of P:', np.round(w, 6))
Ufull = Us[0]
for U in Us[1:]: Ufull = np.kron(Ufull, U)
B2 = Ufull.conj().T @ B
# make the 2x2 Gram of the diagonal 'charge' operators diagonal: use H = sum_s diag(0,1,2)_s
H = np.diag([sum(np.unravel_index(i, dims)) for i in range(27)]).astype(float)
w, V = np.linalg.eigh(B2.conj().T @ H @ B2); B2 = B2 @ V
print('charge expectation of basis vectors', np.round(w, 4))
for j in range(2):
    v = B2[:, j]; v = v * np.exp(-1j*np.angle(v[np.argmax(abs(v))]))
    idx = np.argsort(-abs(v))
    print('vector', j, ':', ', '.join('%s:%.3f%+.3fi' % (''.join(map(str, np.unravel_index(i, dims))), v[i].real, v[i].imag) for i in idx[:14] if abs(v[i]) > 1e-3))
