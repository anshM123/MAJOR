# verify: for qubits, 1 - S1 + S2 = 2^n mu([n]) + sum_C r(|C|) lambda(C), r(c) = 2c^2-4c+1-(-1)^c >= 0,
# lambda(C) = <x (x) ybar, Phi+_C (1-Phi+)_{C^c} x (x) ybar> >= 0
import numpy as np, itertools
from bonlib import overlaps, pattern_measure
rng = np.random.default_rng(5)
for n in (3,4,5,6):
    d = 2
    x = rng.standard_normal(d**n)+1j*rng.standard_normal(d**n); y = rng.standard_normal(d**n)+1j*rng.standard_normal(d**n)
    x/=np.linalg.norm(x); y/=np.linalg.norm(y)
    ov = overlaps(x,y,n,d)
    S = [sum(v for J,v in ov.items() if len(J)==k) for k in range(n+1)]
    # lambda directly: v = x (x) conj(y), reorder to pairs (x_i, ybar_i)
    v = np.einsum('a,b->ab', x, y.conj()).reshape([d]*(2*n))
    v = np.transpose(v, [a for i in range(n) for a in (i, i+n)]).reshape([d*d]*n)
    phi = np.eye(d).ravel()/np.sqrt(d); Pp = np.outer(phi,phi); Pm = np.eye(d*d)-Pp
    lam = {}
    for C in itertools.product([0,1], repeat=n):
        w = v
        for i,c in enumerate(C):
            w = np.moveaxis(np.tensordot((Pp if c else Pm), w, axes=([1],[i])), 0, i)
        lam[C] = np.vdot(v, w).real
    mu = pattern_measure(x,y,n,d)
    r = lambda c: 2*c*c-4*c+1-(-1)**c
    lhs = 1 - S[1] + S[2]
    rhs = 2**n*mu[tuple(range(n))] + sum(r(sum(C))*l for C,l in lam.items())
    print(n, "1-S1+S2 =", round(lhs,12), " rhs =", round(rhs,12), " min lambda =", round(min(lam.values()),14),
          " check P(C>=J)=2^-|J| muhat:", max(abs(sum(l for C,l in lam.items() if all(C[j] for j in J)) - 2**-len(J)*ov[J]) for J in ov))
