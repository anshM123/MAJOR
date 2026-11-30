"""For each census zero thin at exactly one copy s: test whether P = P_Q (x) |a><a| (operator-Schmidt rank one across
s | rest), i.e. the family B_J with |J| = 1.  Prints the second operator-Schmidt coefficient (0 for the family)."""
import glob, numpy as np
from zrlib import *
from zrlib import _mat
for f in sorted(glob.glob('census_N*_s*_*.npy')):
    N = int(f.split('_N')[1].split('_')[0])
    Xh = np.load(f)
    lm = local_min_eigs(Xh, N)
    thin = [s for s in range(N) if lm[s] < 1e-6]
    if len(thin) != 1: 
        print(f, "thin at", len(thin), "copies"); continue
    s = thin[0]
    P = Xh @ Xh.T
    T = P.reshape([3] * (2 * N))
    perm = [s, N + s] + [r for r in range(N) if r != s] + [N + r for r in range(N) if r != s]
    M = np.transpose(T, perm).reshape(9, -1)
    sv = np.linalg.svd(M, compute_uv=False)
    print(f, "thin copy", s, "op-Schmidt coeffs across s|rest:", np.round(sv[:3] / sv[0], 8))
