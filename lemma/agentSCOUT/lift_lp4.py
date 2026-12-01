"""Does the sharp s=2/5 margin at n sites follow LINEARLY from the s=1/2 endpoint at all m <= n sites
(lifted), plus CS_J, monogamy and h >= 0?  (n=2: yes, l_{2/5} = (5/9) 4 q_{1/2} + (2/9)(||C||^2-|TrC|^2/2).)"""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from lift_lp import *
def build4(n):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}; rows = []
    def add(nu, K):
        rest = [j for j in range(n) if j not in K]
        for R in subsets(rest):
            v = np.zeros(len(JJ))
            for Jp, c in nu.items(): v[idx[Jp | R]] += c
            rows.append(v)
    for k in range(0, n+1):
        for K in itertools.combinations(range(n), k):
            Ks = sorted(K); K = frozenset(K)
            if k == 0: add({frozenset(): 1.0}, K); continue
            add({frozenset(): 2.0, K: -1.0}, K)
            d = {frozenset(): float(k+1)}
            for a in K: d[frozenset([a])] = -1.0
            add(d, K)
            if k >= 2: add({frozenset(Ks[i] for i in J): c for J, c in endpoint(k, 0.5).items()}, K)
    return JJ, np.array(rows)
for n in (2, 3, 4, 5, 6):
    JJ, A = build4(n); e0 = np.zeros(len(JJ)); e0[0] = 1
    res = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]),
                  b_eq=target(n, 0.4, False), bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
    print(f"n={n}: from endpoints(1/2) at all m<=n + CS + monogamy: q_(2/5)/||C||^2 >= {-res.fun:.6f}   mu_n = {0.6**n/3:.6f}  ratio {-res.fun/(0.6**n/3):.4f}", flush=True)
