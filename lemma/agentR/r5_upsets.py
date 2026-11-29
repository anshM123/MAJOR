"""Set-level dominance: for every up-set A of 2^[k], is max_{rank2} P(T in A) = max_j P*_j(T in A)?
P*_j: independent Bernoulli, site j with prob 2/3, others 1/3."""
import numpy as np, sys, itertools, time
from rlib import *
k=int(sys.argv[1]); starts=int(sys.argv[2]); L=Law(k)
subsets=list(range(2**k))
def is_up(A):
    return all(((s|(1<<i)) in A) for s in A for i in range(k))
# enumerate up-sets via antichains: generate all up-sets by brute force over monotone functions (k<=4)
ups=[]
if k<=4:
    for bits in range(1,2**(2**k)-1):
        A={s for s in subsets if bits>>s&1}
        if is_up(A): ups.append(A)
print(len(ups),"nontrivial up-sets")
def pstar(A,j):
    tot=0
    for s in A:
        p=1
        for i in range(k):
            q=2/3 if i==j else 1/3
            p*= q if s>>i&1 else 1-q
        tot+=p
    return tot
worst=-1
for A in ups:
    g=np.array([1.0 if s in A else 0.0 for s in subsets])
    val,C=L.maximise(L.wdiag_from_setf(g),starts=starts,seed=len(A),iters=80,tol=1e-11)
    ps=max(pstar(A,j) for j in range(k))
    worst=max(worst,val-ps)
    flag='VIOL' if val>ps+1e-8 else ''
    print(f"A(min elems)={sorted(min(A,key=lambda s:0) for _ in [0]) and sorted([s for s in A if not any((t!=s and (t&s)==t) for t in A)])} max={val:.9f} P*={ps:.9f} diff={val-ps:+.2e} {flag}",flush=True)
print("worst diff",worst)
