import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(4)
for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy']:
    P = normP(np.load(f)); s, x = supP3(P, rng)
    n = x[:3]+1j*x[3:]; n /= np.linalg.norm(n)
    print(f'{os.path.basename(f):22s} sumC2 {lhs(P):.6f}  sup_n P3 {s:.6f}  diff {s-lhs(P):+.2e}  n* {np.round(np.abs(n),3)}', flush=True)
