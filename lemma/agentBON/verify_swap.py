# third check: ||(sum_i F_i - 1) w||^2 >= n-1 is the BON claim; compute directly on w = x (x) y
import sys, numpy as np
fn, n, d = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); D = d**n
z = np.load(fn); x = z[:D]/np.linalg.norm(z[:D]); y = z[D:]/np.linalg.norm(z[D:])
w = np.einsum('a,b->ab', x, y).reshape([d]*(2*n))
Nw = -w.copy()
for i in range(n): Nw = Nw + np.swapaxes(w, i, i+n)   # F_i swaps site i of copy 1 with site i of copy 2
val = np.vdot(Nw, Nw).real
print(f"||(sum F_i - 1) w||^2 = {val:.8f}   (BON requires >= n-1 = {n-1});  implied S1-S2 = {(n+1-val)/2:.8f}")
