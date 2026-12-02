"""Hessian of the AH_tw basis-form ratio R' at the converged OUT local maxima (n = 2): all eigenvalues <= 0 (up to gauge zeros)."""
import sys, os, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ext import *
for f in sorted(glob.glob(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'pts', 'ah2_n2_d*_s1_*.npy'))):
    d = int(f.split('_d')[1][0]); n = 2
    sys.argv = ['crit_ah2.py', str(n), str(d), '0', '0']
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'crit_ah2.py')).read()
    exec(src.split('print(f"# AH_tw')[0])
    x = np.load(f); v = -negR(torch.tensor(x)).item()
    if abs(v - 5 / 6) > 1e-6: continue
    H = torch.autograd.functional.hessian(lambda y: -negR(y), torch.tensor(x)).numpy(); w = np.linalg.eigvalsh((H + H.T) / 2)
    U, V = [W.detach() for W in frames(torch.tensor(x))]
    print(f"{os.path.basename(f)}: R' = {v:.12f}  Hessian eigenvalues: max {w.max():+.2e}, #>1e-6: {(w > 1e-6).sum()}, "
          f"#|.|<1e-6: {(abs(w) <= 1e-6).sum()}, min {w.min():+.3f};  eps(U,V) = {eps_pair(U, V, n, d):.3e}", flush=True)
