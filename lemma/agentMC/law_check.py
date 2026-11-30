"""Law-level (click-diagonal, symmetrised) tests of formal diffuse laws against the W-calculus.
Generator: block A (size a) carrying a symmetric block click function h(j), j=|X cap A|;
t sites with Q+4Phi (weight 4 per click); Q on the rest.  Value on law y = sum_k P_k * E_X[...]."""
import numpy as np
from math import comb

def gen_val(n, a, t, k, h):
    tot = comb(n, a)*comb(n-a, t); v = 0.0
    for j in range(0, min(k, a)+1):
        l = k-j
        if l > t or l < 0: continue
        if n-k < a-j or a-j < 0: continue
        if n-k-(a-j) < t-l: continue
        ways = comb(k, j)*comb(n-k, a-j)*comb(n-k-(a-j), t-l)
        v += ways*h(j)*4.0**l
    return v/tot

def law_val(n, P, a, t, h):
    return sum(P[k]*gen_val(n, a, t, k, h) for k in range(len(P)) if P[k] != 0 and k <= n)

def min_over(n, P, sizes, h):
    best = (np.inf, None)
    for a in sizes:
        if a > n: continue
        for t in range(0, n-a+1):
            v = law_val(n, P, a, t, h)
            if v < best[0]: best = (v, (a, t))
    return best

def r(P, sigma): return sum(p*(-sigma)**k for k, p in enumerate(P))

W = lambda j: (-0.5)**j
FO1 = lambda j: 2/3 - (1.0 if j == 1 else 0.0)
def TB(sig, M): return lambda j: (-sig)**j if j <= M else 0.0

laws = {
 'L1 diffuse (1/15,3/5,1/3)': [1/15, 3/5, 1/3],
 'L2 eps-pair (0.02,0.96,0.02)': [0.02, 0.96, 0.02],
 'L3 (0.05,0.40,0.55)': [0.05, 0.40, 0.55],
 'L4 spike K=3 (0.004,0,0,0.996)': [0.004, 0, 0, 0.996],
}
for name, P in laws.items():
    print(f"== {name}: r_2/5 = {r(P,0.2):+.5f}, r_1/2 = {r(P,0.5):+.5f}, E K = {sum(k*p for k,p in enumerate(P)):.3f}")
    for n in (8, 12, 20, 40, 80, 160):
        line = f"  n={n:3d}"
        for lab, sizes, h in [('EP2', range(0,3), W), ('EP3', range(0,4), W), ('EP7', range(0,8), W)]:
            v, arg = min_over(n, P, sizes, h); line += f" | {lab}: {v:+.4f}"
        # FO1 on blocks of every size (FO1 is valid on all rank-2, any size)
        v, arg = min_over(n, P, range(0, n+1), FO1); line += f" | FO1(any block): {v:+.4f} at {arg}"
        v, arg = min_over(n, P, range(0, n+1), TB(0.2, 2)); line += f" | TB2(2/5): {v:+.5f}"
        v, arg = min_over(n, P, range(0, n+1), TB(0.5, 2)); line += f" | TB2(1/2): {v:+.5f}"
        print(line)
