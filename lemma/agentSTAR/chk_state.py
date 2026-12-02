import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../agentCCKW')))
import numpy as np
from slib import *
from roof import roof
from vproj import V3
rng = np.random.default_rng(5)
P = np.load(sys.argv[1]); s = sigma(P)
print('eig', np.round(np.linalg.eigvalsh(s), 6))
L = lhs(P); v2, e = V2(P, rng, starts=30); v3 = V3(s, rng, starts=20)
R, _ = roof(s, 3, rng=rng, starts=8); V = Tval(P) - R
print(f'sumC2 {L:.8f}  V2 {v2:.8f}  V3 {v3:.8f}  V(roof) {V:.8f}  T {Tval(P):.8f}')
print('plane C', [conc(P, p) for p in PL])
