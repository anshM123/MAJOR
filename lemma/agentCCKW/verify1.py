"""Re-evaluate LHS and V = T - R for a saved rho with many inner starts.  usage: verify1.py file d"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from lib import lhs, T, compress, planes, conc
from roof import roof
import torch; from tlib import lam
rho = np.load(sys.argv[1]); d = int(sys.argv[2])
Rb = min(roof(rho, d, K=K, starts=6, rng=np.random.default_rng(K))[0] for K in (d*d, d*d+3))
lamsq = sum(lam(torch.tensor(compress(rho, d, p)))[0].item()**2 for p in planes(d))
print('T', T(rho, d), 'R<=', Rb, 'V>=', T(rho, d)-Rb, ' sumC^2', lhs(rho, d), ' sum lam1^2', lamsq)
print('eig rho', np.round(np.linalg.eigvalsh(rho), 5))
