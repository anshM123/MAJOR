import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
import glob
rng = np.random.default_rng(6)
fs = ['../agentSTAR/np_3_1e-3.npy', '../agentSTAR/np3_2_6_1e-3.npy', '../agentSTAR/np3_3_6_1e-3.npy', '../agentSTAR/npT_3_9_1e-2.npy', '../agentSTAR/npT_4_9_1e-2.npy', '../agentSTAR/advP_np_3_eps0.01_s3.npy'] + sorted(glob.glob('../agentCCKW/adv1_3_A_*.npy'))[:3]
for f in fs:
    A = np.load(f)
    P = A if A.ndim == 3 else psi_of_sigma(A)
    P = normP(P); s, x = supP3(P, rng, starts=20); L = lhs(P); T = Tval(P)
    print(f'{os.path.basename(f):26s} r={P.shape[2]} sumC2 {L:.7f}  supP3 {s:.7f}  (supP3-sumC2)/T {(s-L)/T:+.3e}  (T-sumC2)/T {(T-L)/T:.2e}', flush=True)
