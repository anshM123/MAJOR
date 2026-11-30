# explicit family at n=4: x = a|0000> + b sum_P |0>_{P^c} |phi_m>_P,  y = -a|0000> + b sum_P |0>_{P^c}|phi_m>_P
# phi_m = maximally entangled on span{1..m} (x) span{1..m}; local dim d = m+1.
import numpy as np, itertools
from bonlib import overlaps
n = 4
def vecs(m, u):
    d = m+1; a = np.sqrt(u); b = np.sqrt((1-u)/6)
    phi = np.zeros((d,d)); 
    for t in range(1,d): phi[t,t] = 1/np.sqrt(m)
    x = np.zeros([d]*n); x[0,0,0,0] = a
    base = np.zeros([d]*n)
    for P in itertools.combinations(range(n),2):
        T = np.einsum('ab,c,e->abce', phi, np.eye(d)[0], np.eye(d)[0])   # pair on axes 0,1 then zeros
        rest = [k for k in range(n) if k not in P]
        base += np.transpose(T, np.argsort(list(P)+rest))
    x = x + b*base; y = -x + 2*b*base
    return x.ravel(), y.ravel(), d
for m in range(1, 9):
    best = max(((lambda ov: (sum(ov[(i,)] for i in range(n)) - sum(ov[J] for J in itertools.combinations(range(n),2))))(overlaps(*vecs(m,u)[:2], n, m+1, kmax=2)), u) for u in np.linspace(0.05,0.6,111))
    print(f"m={m} d={m+1}: max S1-S2 over u = {best[0]:.6f} at a^2={best[1]:.3f}")
