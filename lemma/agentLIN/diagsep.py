"""Separable phase-independent certificate for the diagonal sub-family:
choose for every sector S and every point p in I_S a real vector c_{S,p} with Pi(c_{S,p}) = Pi(delta_p),
such that for every k: sum_S 2^{|S|+1} max_{p in I_S} |c_{S,p}(k)| <= w_k.  LP value s* (<= 1 means a
choice-independent certificate exists)."""
import sys, os, itertools; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, cvxpy as cp
n = int(sys.argv[1])
subs = [S for r in range(n+1) for S in itertools.combinations(range(n), r)]
pts = list(itertools.product(range(4), repeat=n)); N = len(pts); pid = {p:k for k,p in enumerate(pts)}
w = np.array([3.0**sum(1 for a in p if a==0) for p in pts])
R1 = 0.5*np.ones((4,4)) - np.eye(4); Rn = np.array([[1.0]])
for _ in range(n): Rn = np.kron(Rn, R1)
eta = (-1)**(n-1); Pi = (np.eye(N) + eta*Rn)/2
ev, evec = np.linalg.eigh(Pi); K = evec[:, ev < 0.5]; kd = K.shape[1]
IS = {S: [p for p in pts if all(p[j]==0 for j in S)] for S in subs}
s = cp.Variable(); cons = []; load = 0
for S in subs:
    m = cp.Variable(N, nonneg=True)
    Y = cp.Variable((kd, len(IS[S])))
    C = np.eye(N)[:, [pid[p] for p in IS[S]]] + K @ Y
    cons += [cp.abs(C) <= cp.reshape(m, (N,1)) @ np.ones((1, len(IS[S])))]
    load = load + 2*2**len(S)*m
cons += [load <= s*w]
prob = cp.Problem(cp.Minimize(s), cons); prob.solve(solver='CLARABEL' if 'CLARABEL' in cp.installed_solvers() else None)
print(f'n={n}: separable certificate LP value s* = {s.value:.8f}')
