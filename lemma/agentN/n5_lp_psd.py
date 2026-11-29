"""LP relaxation for PSD rank-2 C on (C^d)^{(x)k}: C = Tr_a |X><X|, X pure on k sites + qubit ancilla a.
Variables a(S) = Tr rho_S^2 (S = kept set, bit k = ancilla).  Constraints (all valid):
  (B) Bell/sector-length positivity with local dims (d,...,d,2);  (S) swap-sector (Rains shadow) positivity;
  (P) Schmidt symmetry a(S) = a(S^c);  a(full) = 1 (pure).
Objective: q_k(t,C)/||C||^2 is a ratio; we minimise q - mu*||C||^2 (homogeneous, ||C||^2 = a([k]) = a({anc}))."""
import numpy as np, sys
from scipy.optimize import linprog
pc = lambda x: bin(x).count('1')
def lp(k, d, t, shadow=True, bell=True, ret=False):
    n = k+1; N = 1 << n; full = N-1; K = (1 << k)-1
    dims = [d]*k + [2]
    c = np.zeros(N)
    for J in range(1 << k): c[K & ~J] += (-t)**pc(J)
    mu = (1-2*t)*(1-t)**(k-1)
    c[K] -= mu
    A_ub, b_ub = [], []
    if bell:
        for S in range(N):
            row = np.zeros(N); sub = S
            while True:
                row[sub] += (-1)**pc(S & ~sub) * np.prod([dims[i] for i in range(n) if sub >> i & 1])
                if sub == 0: break
                sub = (sub-1) & S
            A_ub.append(-row); b_ub.append(0)
    if shadow:
        for T in range(N):
            row = np.zeros(N)
            for S in range(N): row[S] += (-1)**pc(S & T)
            A_ub.append(-row); b_ub.append(0)
    A_eq, b_eq = [np.eye(N)[full]], [1.0]
    for S in range(N):
        if S < (full & ~S):
            row = np.zeros(N); row[S] = 1; row[full & ~S] = -1; A_eq.append(row); b_eq.append(0)
    r = linprog(c, A_ub=np.array(A_ub) if A_ub else None, b_ub=b_ub if b_ub else None, A_eq=np.array(A_eq), b_eq=b_eq,
                bounds=[(0, 1)]*N, method='highs')
    return (r.fun, r) if ret else r.fun
if __name__ == "__main__":
    for k in [2, 3, 4]:
        for d in [2, 3, 4, 8, 50]:
            vals = [lp(k, d, t) for t in (0.3, 0.45, 0.5)]
            print(f"k={k} d={d}: min (q - mu||C||^2) at t=0.3,0.45,0.5:", np.round(vals, 7))
