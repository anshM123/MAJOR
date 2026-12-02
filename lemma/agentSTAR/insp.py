import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from slib import *
for f in sys.argv[1:]:
    P = np.load(f); s = sigma(P); rB = np.einsum('lalb->ab', s.reshape(2, 3, 2, 3))
    X = P[:, :, 0]; Dm = P[:, :, 1:]
    # fraction of perturbation outside row space of X (B-support of pure part)
    Q, _ = np.linalg.qr(X.T); proj = np.eye(3) - Q @ Q.conj().T
    out = np.linalg.norm(np.einsum('lac,ab->lbc', Dm, proj.T))**2/np.linalg.norm(Dm)**2
    print(f, 'eig rho_B', np.round(np.linalg.eigvalsh(rB), 5), 'T', round(Tval(P), 5), 'pert. weight outside supp_B(X):', round(out, 5))
