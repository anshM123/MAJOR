"""Relation between the P3 maximiser n* and the optimal orthonormal-basis measurement (V3)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
rng = np.random.default_rng(19)
for f in ['../agentSTAR/twoout_counter.npy', '../agentSTAR/plane_counter.npy', '../agentSTAR/npT_3_9_1e-2.npy', '../agentSTAR/npT_4_9_1e-2.npy']:
    P = normP(np.load(f)); s, x = supP3(P, rng, starts=20); n = x[:3]+1j*x[3:]; n /= np.linalg.norm(n)
    v3, xq = Vlow(P, rng, K=3, starts=8)
    Q = orthT(torch.complex(torch.tensor(xq[:9]), torch.tensor(xq[9:])).reshape(3, 3)).numpy()   # rows = conj of POVM vectors
    ov = np.abs(Q @ n)    # |<conj(row), n>| overlaps with basis vectors e_k = conj(Q[k])
    print(f'{os.path.basename(f):22s} sumC2 {lhs(P):.7f} supP3 {s:.7f} V3 {v3:.7f}  overlaps |<f_k,n*>| {np.round(np.sort(ov)[::-1],4)}')
