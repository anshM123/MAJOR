import numpy as np
from stmtA import run
np.set_printoptions(precision=3, suppress=True, linewidth=200)
v, J, Q, st = run(2, 'ppt')
print(v)
w, V = np.linalg.eigh(J); print('eig J', w[w > 1e-6])
for k in np.where(w > 1e-6)[0]:
    vec = V[:, k].reshape(2, 2, 2, 2)  # Ain Bin Aout Bout
    M = vec.transpose(0, 2, 1, 3).reshape(4, 4)  # (Ain Aout) x (Bin Bout)
    print('schmidt', np.linalg.svd(M, compute_uv=False))
u = np.array([1, 0, 0, 1.]); U = np.kron(u[:, None], np.eye(4))
print(U.T @ J @ U)
wq = np.linalg.eigvalsh(Q); print('eig Q', wq)
