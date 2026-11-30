"""PPT (4x4) relaxation of (TF') in the TF class.
Operators X_{kl} = x_k y_l^dag, x=(z,a), y=(b,v); R=X_11, T=X_22; crossed X_12=z v^dag, X_21=a b^dag.
Variables: sector Grams Gam_K[(kl),(k'l')] = <(X_kl)_K,(X_k'l')_K>  (K subset of [n]) , PSD.
Valid constraints (true data):
  (P)  Gam_K >= 0                         (sector picture, operators |X>> with Phi-projectors)
  (PT) [sum_K mu_sig(K) Gam_K]^Gamma >= 0 for every sig in {+,-}^n, mu_sig(K)=prod_{i in K}(1+3 sig_i)
       (= 2^n Gram of u_kl = x_k (x) y_l under Pi_sig = prod (I+sig_i F_i)/2).
  (N)  sum_K Gam_K = diag(p_k q_l)  (orthogonal frames)  [or free if nonorth]
  class: Gam_K[11,11]=Gam_K[22,22]=0 for |K|>=3 ; w^T Gam_K w = 0, w=e11+e22, for |K|=2.
Objective: maximise  S1 - 2 NR = 3 sum_{|K|=1} w^T Gam_K w - 2 (Gam_tot[11,11]+Gam_tot[22,22]).
usage: python sdp.py n [s2/s1] [real 1/0]
"""
import sys, itertools, numpy as np, cvxpy as cp

idx = {(k, l): 2 * k + l for k in range(2) for l in range(2)}
P = np.zeros((16, 16))
for k, l, k2, l2 in itertools.product(range(2), repeat=4):
    # M^G[(k,l),(k2,l2)] = M[(k,l2),(k2,l)]
    P[idx[k, l] * 4 + idx[k2, l2], idx[k, l2] * 4 + idx[k2, l]] = 1


def PT(M):
    return cp.reshape(P @ cp.vec(M, order='C'), (4, 4), order='C')


def build(n, g=1.0, real=True, orth=True, extra=None):
    subsets = [K for r in range(n + 1) for K in itertools.combinations(range(n), r)]
    G = {K: (cp.Variable((4, 4), symmetric=True) if real else cp.Variable((4, 4), hermitian=True)) for K in subsets}
    cons = [G[K] >> 0 for K in subsets]
    w = np.zeros(4); w[idx[0, 0]] = 1; w[idx[1, 1]] = 1
    for sig in itertools.product([1, -1], repeat=n):
        M = sum(np.prod([1 + 3 * sig[i] for i in K]) * G[K] for K in subsets)
        Mt = PT(M)
        cons.append((Mt + Mt.T) / 2 >> 0 if real else Mt >> 0)
    tot = sum(G[K] for K in subsets)
    s1, s2 = 1.0, g
    if orth:
        cons.append(tot == np.diag([s1 ** 2, s1 * s2, s1 * s2, s2 ** 2]))
    else:
        cons += [tot[0, 0] == s1 ** 2, tot[3, 3] == s2 ** 2]
    for K in subsets:
        if len(K) >= 3:
            cons += [G[K][0, 0] == 0, G[K][3, 3] == 0]
        if len(K) == 2:
            cons.append(w @ G[K] @ w == 0)
    S1 = 3 * sum(w @ G[K] @ w for K in subsets if len(K) == 1)
    NR = tot[0, 0] + tot[3, 3]
    obj = S1 - 2 * NR
    return G, cons, obj, subsets


if __name__ == '__main__':
    n = int(sys.argv[1]); g = float(sys.argv[2]) if len(sys.argv) > 2 else 1.0
    real = bool(int(sys.argv[3])) if len(sys.argv) > 3 else True
    orth = bool(int(sys.argv[4])) if len(sys.argv) > 4 else True
    G, cons, obj, subsets = build(n, g, real, orth)
    pr = cp.Problem(cp.Maximize(obj), cons)
    pr.solve(solver='CLARABEL')
    print(f"n={n} g={g} real={real} orth={orth}: status {pr.status}  max (S1-2NR) = {pr.value:.6g}   (NR={1+g*g})")
    for r in range(n + 1):
        print('  |K|=', r, ' diag sums', np.round(sum(G[K].value for K in subsets if len(K) == r).diagonal(), 4))
