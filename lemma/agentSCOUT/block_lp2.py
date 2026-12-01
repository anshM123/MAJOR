"""(i) exact n=3 identity:  (3/2)(q_{3,2/5}-mu_3||C||^2)/(27/125)
      = (2/27)(2||C||^2-|TrC|^2) + (140/27) q_{3,1/2}(C) + (10/27) sum_j q_{1/2}^{(j | rest)}(C)
   where q^{(A|B)}_{1/2} = ||C||^2 - (||Tr_A C||^2+||Tr_B C||^2)/2 + |TrC|^2/4 (two-block endpoint, BGH).
(ii) n = 4, 5: LP with block lifts of the s=1/2 endpoint for 2..n blocks: does the sharp 2/5 margin follow?"""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentSCOUT")
import numpy as np, itertools
from scout import *
from lift_lp import subsets, target, linprog
rng = np.random.default_rng(3)
for _ in range(3):
    U = rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); V = rng.standard_normal((27,2))+1j*rng.standard_normal((27,2)); C = U@V.conj().T
    h = trnorms(C, 3); f = frozenset; h0 = h[f()]; h123 = h[f([0,1,2])]
    bip = sum(h0 - (h[f([j])] + h[f(set(range(3))-{j})])/2 + h123/4 for j in range(3))
    lhs = 1.5*(q_direct(C,3,0.4)-mu(3)*h0)/(27/125); rhs = (2/27)*(2*h0-h123) + (140/27)*q_direct(C,3,0.5) + (10/27)*bip
    print("n=3 identity:", lhs, rhs)
def build_blocks_all(n):
    JJ = subsets(range(n)); idx = {J: i for i, J in enumerate(JJ)}; seen = set(); out = []
    def addrow(d):
        v = np.zeros(len(JJ))
        for J, c in d.items(): v[idx[J]] += c
        key = tuple(np.round(v, 9))
        if key not in seen: seen.add(key); out.append(v)
    full = frozenset(range(n))
    for R in subsets(range(n)):
        addrow({R: 1.0}); rest = sorted(full - R)
        for J in subsets(rest):
            if J: addrow({R: 2.0, J | R: -1.0})
        for lab in itertools.product(range(n+1), repeat=len(rest)):     # 0 = identity, i>=1 block label
            blocks = {}
            for s, l in zip(rest, lab):
                if l: blocks.setdefault(l, set()).add(s)
            bl = list(blocks.values())
            if len(bl) < 2: continue
            labs = sorted(blocks); 
            if labs != list(range(1, len(bl)+1)): continue
            if [min(blocks[i]) for i in labs] != sorted(min(b) for b in bl): continue
            d = {}
            for k in range(len(bl)+1):
                for c in itertools.combinations(range(len(bl)), k):
                    J = R.union(*[frozenset(bl[i]) for i in c]); d[J] = d.get(J, 0) + (-0.5)**k
            addrow(d)
    return JJ, np.array(out)
for n in (3, 4, 5):
    JJ, A = build_blocks_all(n); e0 = np.zeros(len(JJ)); e0[0] = 1
    res = linprog(np.concatenate([np.zeros(len(A)), [-1]]), A_eq=np.hstack([A.T, e0[:, None]]), b_eq=target(n, .4, False),
                  bounds=[(0, None)]*len(A)+[(None, None)], method='highs')
    print(f"n={n} (#ineq {len(A)}): from s=1/2 endpoints on all block partitions + CS:  q_(2/5)/||C||^2 >= {-res.fun:.6f}  mu_n={0.6**n/3:.6f}", flush=True)
