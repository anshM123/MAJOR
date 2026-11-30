"""LP bound for r 'bad' blocks (free sites m=1, or Sym^3 blocks) tensored with separable PSD good blocks.
Variables X_T, T subset of bad blocks. q = sum_T prod_{i in T}(-b_i) X_T.
Constraints [proved in SYM2.md]: X_T >= 0;  X_T <= (2/D_T) sum_{S subset T} X_S / kappa_{T\\S};  X_empty = 1."""
import itertools, sys
import numpy as np
from scipy.optimize import linprog
from fractions import Fraction as Fr
TYPES = {'1': dict(b=Fr(1, 5), kappa=Fr(1), D=3), '3': dict(b=Fr(1, 25), kappa=Fr(1, 15), D=10)}

def lp(blocks):
    r = len(blocks)
    subs = [T for k in range(r + 1) for T in itertools.combinations(range(r), k)]
    idx = {T: i for i, T in enumerate(subs)}
    c = np.zeros(len(subs))
    for T in subs:
        c[idx[T]] = float(np.prod([-TYPES[blocks[i]]['b'] for i in T])) if T else 1.0
    Aub, bub = [], []
    for T in subs[1:]:
        DT = np.prod([TYPES[blocks[i]]['D'] for i in T])
        row = np.zeros(len(subs)); row[idx[T]] += 1
        for k in range(len(T) + 1):
            for S in itertools.combinations(T, k):
                rest = [i for i in T if i not in S]
                row[idx[S]] -= 2.0 / DT / float(np.prod([TYPES[blocks[i]]['kappa'] for i in rest]) if rest else 1)
        Aub.append(row); bub.append(0.0)
    Aeq = np.zeros((1, len(subs))); Aeq[0, 0] = 1
    res = linprog(c, A_ub=np.array(Aub), b_ub=bub, A_eq=Aeq, b_eq=[1], bounds=(0, None), method='highs')
    return res.fun if res.status == 0 else ('unbounded' if res.status == 3 else res.status)

for spec in sys.argv[1:]:
    print(spec, lp(list(spec)))
