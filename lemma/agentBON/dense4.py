# dense alternating search + LBFGS polish for general n,d (small D). M_y built densely.
import sys, time, numpy as np, itertools
from scipy.optimize import minimize
n, d, starts, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
D = d**n; rng = np.random.default_rng(seed)
def rdm(psi, J):
    T = psi.reshape([d]*n); rest = [a for a in range(n) if a not in J]
    A = np.moveaxis(T, list(J)+rest, list(range(n))).reshape(d**len(J), -1); return A @ A.conj().T
def embed(R, J):
    # R (x) I_rest as dense D x D with correct ordering
    k = len(J); rest = [a for a in range(n) if a not in J]
    big = np.kron(R, np.eye(d**(n-k))).reshape([d]*(2*n))
    perm = list(J)+rest; inv = np.argsort(perm)
    return big.transpose(list(inv)+[n+i for i in inv]).reshape(D, D)
Js = [((i,),1.0) for i in range(n)] + [(J,-1.0) for J in itertools.combinations(range(n),2)]
def M(y): return sum(c*embed(rdm(y,J),J) for J,c in Js)
best = -9; t0=time.time()
for s in range(starts):
    y = rng.standard_normal(D)+1j*rng.standard_normal(D); y/=np.linalg.norm(y); prev=-9
    for it in range(500):
        w,V = np.linalg.eigh(M(y)); x = V[:,-1]
        w,V = np.linalg.eigh(M(x)); y = V[:,-1]; lam = w[-1]
        if lam-prev < 1e-12: break
        prev = lam
    best = max(best, lam); print(f"start {s}: {lam:.10f} its {it}", flush=True)
print(f"DENSE n={n} d={d}: best {best:.10f} time {time.time()-t0:.0f}s")
