"""(P3-roof): sup_n P3(n) >= Croof(sigma)^2 ?  (P3 lower-bounds V, Croof^2 upper-bounds (Q) and (*)).
supP3_found <= true sup, Croof_found >= true Croof, so found margin <= true margin."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tri import *
import glob
rng = np.random.default_rng(12)
fs = ['../agentSTAR/twoout_counter.npy', '../agentSTAR/starA_counter.npy', '../agentSTAR/plane_counter.npy', '../agentSTAR/np_3_1e-3.npy', '../agentSTAR/np3_3_6_1e-3.npy', '../agentSTAR/npT_3_9_1e-2.npy', '../agentSTAR/npT_4_9_1e-2.npy', '../agentSTAR/advP_np_3_eps0.01_s3.npy'] + sorted(glob.glob('../agentCCKW/adv1_3_A_*.npy'))[:3]
N = int(sys.argv[1]) if len(sys.argv) > 1 else 0
worst = 9
for f in fs + [None]*N:
    if f:
        A = np.load(f); P = A if A.ndim == 3 else psi_of_sigma(A); name = os.path.basename(f)
    else:
        r = int(rng.integers(3, 6)); P = rand_psi(r, rng); name = f'rand r={r}'
        if rng.random() < .5: P[:, :, 1:] *= rng.uniform(.02, .4)
    P = normP(P); s, _ = supP3(P, rng, starts=16); c, _ = Croof(P, rng, starts=6); L = lhs(P); T = Tval(P)
    worst = min(worst, (s - c*c)/T)
    print(f'{name:26s} sumC2 {L:.7f}  Croof^2 {c*c:.7f}  supP3 {s:.7f}  (supP3-Croof^2)/T {(s-c*c)/T:+.3e}', flush=True)
print('worst', worst)
