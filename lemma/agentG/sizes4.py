import numpy as np, itertools, pickle
from site4 import build_site
from math import prod
DOPS, S, REL, WB = build_site()
pickle.dump((S, REL, {j:(WB[j][0], WB[j][2]) for j in WB}, [ [np.array(e) for e in row] for row in []]), open('site4_basic.pkl','wb'))
def perm_op(p):
    P = np.zeros((81,81))
    for idx in itertools.product(range(3), repeat=4):
        new = tuple(idx[p[r]] for r in range(4))
        P[np.ravel_multi_index(new,(3,)*4), np.ravel_multi_index(idx,(3,)*4)] = 1
    return P
def mrep(P):
    return {j: np.array([[np.trace(WB[j][1][i][k] @ P)/(2*j+1) for i in range(WB[j][0])] for k in range(WB[j][0])]) for j in WB}
groups = {'zzzz': list(itertools.permutations(range(4))),
          'zzzb': [p+(3,) for p in itertools.permutations(range(3))],
          'zzbb': [(0,1,2,3),(1,0,2,3),(0,1,3,2),(1,0,3,2)]}
reps = {b: [mrep(perm_op(p)) for p in g] for b, g in groups.items()}
# check homomorphism-ish & orthogonality
JO = [4,3,2,1,0]
for n in [3,4,5]:
    tot = {}
    for b in groups:
        sizes = []
        for lam in itertools.combinations_with_replacement(JO, n):
            # dim of invariants = average trace
            tr = np.mean([prod(np.trace(r[j]) for j in lam) for r in reps[b]])
            sizes.append((int(round(tr)), lam))
        sizes.sort(reverse=True)
        tot[b] = (sum(s*(s+1)//2 for s,_ in sizes), sizes[:3], sum(1 for s,_ in sizes if s>0))
    print(n, tot)
