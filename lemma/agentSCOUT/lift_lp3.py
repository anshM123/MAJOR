"""Induction LP: base = lifts of the (n-1)-site (and all smaller) SHARP s=2/5 statements (assumed true by induction),
the 2-site s=1/2 endpoint, CS_J, monogamy, h>=0.  Can the n-site sharp target be certified linearly?
(If yes, induction would close.)  Also with endpoints q_{m,1/2} >= 0 for all m <= n-1 assumed."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from lift_lp import *
def build3(n, endpoints_upto):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}; rows = []
    def add(nu, K):
        rest = [j for j in range(n) if j not in K]
        for R in subsets(rest):
            v = np.zeros(len(JJ))
            for Jp, c in nu.items(): v[idx[Jp | R]] += c
            rows.append(v)
    for k in range(0, n):
        for K in itertools.combinations(range(n), k):
            Ks = sorted(K); K = frozenset(K)
            if k == 0: add({frozenset(): 1.0}, K); continue
            add({frozenset(): 2.0, K: -1.0}, K)
            d = {frozenset(): float(k+1)}
            for a in K: d[frozenset([a])] = -1.0
            add(d, K)
            sh = {frozenset(Ks[i] for i in J): c for J, c in endpoint(k, 0.4).items()}
            sh[frozenset()] -= 0.6**(k-1)*0.2
            add(sh, K)                                            # sharp s=2/5 on k sites
            if 2 <= k <= endpoints_upto:
                add({frozenset(Ks[i] for i in J): c for J, c in endpoint(k, 0.5).items()}, K)
    return JJ, np.array(rows)
for n in (3, 4, 5, 6):
    for eu in (2, n-1):
        JJ, A = build3(n, eu)
        e0 = np.zeros(len(JJ)); e0[0] = 1
        res = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]),
                      b_eq=target(n, 0.4, False), bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
        print(f"n={n} endpoints(s=1/2) up to {eu} sites + sharp(2/5) below n: best q/||C||^2 >= {-res.fun:+.6f}  (mu_n={0.6**n/3:.6f})", flush=True)
