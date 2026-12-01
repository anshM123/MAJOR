"""lift_lp with more base inequalities: (CS_J) h_J <= 2 h_0 for every J (rank 2: ||Tr_J C||_2 <= ||C||_1),
(MONO_A) sum_{a in A} h_a <= (|A|+1) h_0 (single-copy monogamy, proved in first-order-bound/),
all lifted through trace/identity patterns on the other sites; plus endpoints at 2 (and optionally 3) sites."""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
from lift_lp import *
def build2(n, use3=False):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}
    rows = []
    def add(nu_on_K, K):   # nu keyed by subsets of K (actual site labels)
        rest = [j for j in range(n) if j not in K]
        for R in subsets(rest):
            v = np.zeros(len(JJ))
            for Jp, c in nu_on_K.items(): v[idx[Jp | R]] += c
            rows.append(v)
    for k in range(0, n+1):
        for K in itertools.combinations(range(n), k):
            K = frozenset(K)
            add({frozenset(): 1.0}, K) if k == 0 else None
            if k >= 1:
                add({frozenset(): 2.0, K: -1.0}, K)                       # CS: ||Tr_K C'||^2 <= 2||C'||^2
                d = {frozenset(): float(k+1)}
                for a in K: d[frozenset([a])] = d.get(frozenset([a]), 0) - 1.0
                add(d, K)                                                 # monogamy on K
            if k == 2 or (k == 3 and use3):
                Ks = sorted(K); add({frozenset(Ks[i] for i in J): c for J, c in endpoint(k, 0.5).items()}, K)
    return JJ, np.array(rows)
if __name__ == "__main__":
  s = 0.4
  for use3 in (False, True):
      for n in (2, 3, 4, 5, 6, 7):
          if use3 and n < 3: continue
          JJ, A = build2(n, use3)
          e0 = np.zeros(len(JJ)); e0[0] = 1
          res2 = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]),
                         b_eq=target(n, s, False), bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
          gam = -res2.fun
          print(f"use3={use3} n={n}: #ineq={len(A)}  best certified q_(2/5)/||C||^2 >= {gam:+.6f}   (mu_n={0.6**n/3:.6f}; sharp {'OK' if gam>=0.6**n/3-1e-12 else 'no'}, q>=0 {'OK' if gam>=-1e-12 else 'no'})", flush=True)
