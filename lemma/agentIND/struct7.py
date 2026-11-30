"""pair and triple marginal deviations D_T of a plane (which pairs/triples are uniform)."""
import sys, itertools
import numpy as np
from indlib import *
M = int(sys.argv[1]); X = np.load(sys.argv[2])
for t in (2, 3):
    out = []
    for T in itertools.combinations(range(M), t):
        Ms = [mat(X[:, i], M, T)[0] for i in range(2)]
        d = sum(np.sum((Ms[i] @ Ms[j].T - (np.eye(3 ** t) / 3 ** t if i == j else 0)) ** 2) for i in range(2) for j in range(2))
        out.append((T, d))
    out.sort(key=lambda z: z[1])
    print(f"|T|={t}:", "  ".join(f"{T}:{d:.2e}" for T, d in out))
