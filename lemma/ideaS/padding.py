#!/usr/bin/env python3
"""Padding identity: append a copy with the pair (e0,e0) to a k-copy plane pair.
M_{k+1}(p (x) e0, q (x) e0) = <e0 e0|W_t|e0 e0> * M_k(p,q) = (1-t) M_k(p,q).
Checks the identity numerically and propagates the k=2 KF2 minimiser to k=3..6.
"""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ideas import Setup
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'results')
e0 = np.array([1.0, 0, 0], dtype=complex)

def pad(A, B, times):
    for _ in range(times):
        A = np.kron(A, e0)[:, None] if False else np.column_stack([np.kron(A[:, i], e0) for i in range(2)])
        B = np.column_stack([np.kron(B[:, i], e0) for i in range(2)])
    return A, B

if __name__ == '__main__':
    z = np.load(os.path.join(R, 'KF2_k2_t0.5_sweep_min.npz'))
    A2, B2 = z['A'], z['B']
    print('k=2 KF2 minimiser spectrum (t=0.5):', np.round(np.linalg.eigvalsh(Setup(2, 0.5).gram(A2, B2)), 8))
    for t in (0.5, 0.51, 0.55):
        for j in range(0, 5):
            k = 2 + j
            A, B = pad(A2, B2, j)
            ev = np.linalg.eigvalsh(Setup(k, t).gram(A, B))
            ref = np.linalg.eigvalsh(Setup(2, t).gram(A2, B2)) * (1-t)**j
            print(f"t={t} k={k}: spec={np.round(ev,8)}  KF2={ev[0]+ev[1]:.8f} (2^(1-k)={2.0**(1-k):.8f}) "
                  f"KF3={ev[:3].sum():.8f} (2^(2-k)={2.0**(2-k):.8f}) TR={ev.sum():.6f}  "
                  f"max|spec - (1-t)^j*spec2|={np.abs(np.sort(ev)-np.sort(ref)).max():.1e}")
