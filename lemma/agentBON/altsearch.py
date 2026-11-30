# alternating top-eigenvector search for sup_{x,y} <x, M_y x>, M_y = sum_i rho^y_i - sum_{i<j} rho^y_ij
import sys, time, numpy as np
from scipy.sparse.linalg import LinearOperator, eigsh
from bonlib import *
n, d, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
real = len(sys.argv) > 5 and sys.argv[5] == 'real'
D = d**n; rng = np.random.default_rng(seed)
def top(y, x0):
    y = y/np.linalg.norm(y)
    R1 = [rdm(y,(i,),n,d) for i in range(n)]; P = pairsJ(n); R2 = [rdm(y,J,n,d) for J in P]
    def mv(v):
        v = v.ravel().astype(complex); out = np.zeros_like(v)
        for i in range(n): out += apply_rdm(R1[i],(i,),v,n,d)
        for J,R in zip(P,R2): out -= apply_rdm(R,J,v,n,d)
        return out
    if D <= 300:
        M = np.array([mv(e) for e in np.eye(D)]).T; w, V = np.linalg.eigh((M+M.conj().T)/2); return w[-1], V[:,-1]
    L = LinearOperator((D,D), matvec=mv, dtype=complex)
    w, V = eigsh(L, k=1, which='LA', v0=x0, tol=1e-10); return w[0], V[:,0]
best = -9; t0 = time.time()
for s in range(starts):
    y = rng.standard_normal(D) + (0 if real else 1j*rng.standard_normal(D)); x = rng.standard_normal(D)+0j
    prev = -9
    for it in range(300):
        lam, x = top(y, x); lam2, y = top(x, y)
        if lam2 - prev < 1e-11: break
        prev = lam2
    if lam2 > best: best = lam2; np.save(f"alt_{n}_{d}_{seed}.npy", np.concatenate([x,y]))
    print(f"start {s}: {lam2:.10f} its {it}", flush=True)
print(f"ALT n={n} d={d} seed={seed}: best {best:.10f}  time {time.time()-t0:.0f}s")
