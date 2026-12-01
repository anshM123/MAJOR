import itertools, numpy as np
def all_downsets(n):
    sets = [frozenset(T) for k in range(n+1) for T in itertools.combinations(range(n), k)]
    idx = {T:i for i,T in enumerate(sets)}
    # predecessor lists (T minus one element)
    preds = [[idx[T - {j}] for j in T] for T in sets]
    out = []
    N = len(sets)
    for mask in range(1, 1 << N):
        ok = True
        for i in range(N):
            if mask >> i & 1:
                for p in preds[i]:
                    if not (mask >> p & 1): ok = False; break
                if not ok: break
        if ok: out.append([sets[i] for i in range(N) if mask >> i & 1])
    return out
