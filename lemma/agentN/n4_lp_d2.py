"""Rains-type LP for M_k at d=2.  Rank-2 C on k qubits = Tr_a |X><Y| (a = qubit ancilla).
Variables a'(S) = ||Tr_{S^c} Z||^2, Z=|X><Y| on k+1 qubits, S = kept set (bit k = ancilla).
Constraints: Pauli positivity (d=2 every site), polarised shadow positivity (rho_X, rho_Y PSD), 0<=a'(S)<=a'(full).
Objective: q_k(t,C) = sum_{J subset [k]} (-t)^|J| a(k minus J)  with a'([k]) = ||C||^2 = 1.  Compare with mu_k(t)."""
import numpy as np, sys
from scipy.optimize import linprog
k = int(sys.argv[1]); n = k + 1; N = 1 << n; full = N - 1; anc = 1 << k; K = (1 << k) - 1
pc = lambda x: bin(x).count('1')
def run(t, use_shadow=True, extra=None):
    c = np.zeros(N)
    for J in range(1 << k):
        c[K & ~J] += (-t)**pc(J)
    A_ub, b_ub = [], []
    for S in range(N):              # Pauli positivity: P(supp = S) >= 0
        row = np.zeros(N); sub = S
        while True:
            row[sub] += (-1)**pc(S & ~sub) * 2**pc(sub)
            if sub == 0: break
            sub = (sub - 1) & S
        A_ub.append(-row); b_ub.append(0)
    if use_shadow:
        for T in range(N):          # sum_S (-1)^{|S cap T|} Tr(rho_X^S rho_Y^S) >= 0, Tr(..)=a'(S^c)
            row = np.zeros(N)
            for S in range(N): row[full & ~S] += (-1)**pc(S & T)
            A_ub.append(-row); b_ub.append(0)
    for S in range(N):
        row = np.zeros(N); row[S] = 1; row[full] -= 1; A_ub.append(row); b_ub.append(0)
    A_eq = [np.eye(N)[K]]; b_eq = [1]
    r = linprog(c, A_ub=np.array(A_ub), b_ub=b_ub, A_eq=np.array(A_eq), b_eq=b_eq, bounds=[(0, None)]*N, method='highs')
    return r.fun
for t in [0.2, 0.3, 0.4, 0.45, 0.5]:
    mu = (1-2*t)*(1-t)**(k-1)
    print(f"k={k} t={t}: LP(shadow) = {run(t):.6f}  LP(no shadow) = {run(t, False):.6f}  mu = {mu:.6f}")

# PSD case X = Y: add Schmidt symmetry a'(S) = a'(S^c)
def run_psd(t):
    c = np.zeros(N)
    for J in range(1 << k): c[K & ~J] += (-t)**pc(J)
    A_ub, b_ub = [], []
    for S in range(N):
        row = np.zeros(N); sub = S
        while True:
            row[sub] += (-1)**pc(S & ~sub) * 2**pc(sub)
            if sub == 0: break
            sub = (sub - 1) & S
        A_ub.append(-row); b_ub.append(0)
    for T in range(N):
        row = np.zeros(N)
        for S in range(N): row[full & ~S] += (-1)**pc(S & T)
        A_ub.append(-row); b_ub.append(0)
    A_eq = [np.eye(N)[K]]; b_eq = [1]
    A_eq.append(np.eye(N)[full]); b_eq.append(1)    # pure: purity 1 ... but then ||C||^2 = a'(K) fixed? use homogeneous: drop
    A_eq.pop(); b_eq.pop()
    for S in range(N):
        if S < (full & ~S):
            row = np.zeros(N); row[S] = 1; row[full & ~S] = -1; A_eq.append(row); b_eq.append(0)
    for S in range(N):
        row = np.zeros(N); row[S] = 1; row[full] -= 1; A_ub.append(row); b_ub.append(0)
    r = linprog(c, A_ub=np.array(A_ub), b_ub=b_ub, A_eq=np.array(A_eq), b_eq=b_eq, bounds=[(0, None)]*N, method='highs')
    return r.fun
for t in [0.2, 0.3, 0.4, 0.45, 0.5]:
    print(f"  PSD LP k={k} t={t}: {run_psd(t):.6f}  mu={(1-2*t)*(1-t)**(k-1):.6f}")
