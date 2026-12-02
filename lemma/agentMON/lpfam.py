"""Symmetrised qubit LP for T1 / MON with many anticommuting-family cuts (type-biased randomised greedy cliques).
usage: lpfam.py n nsamples [maxtypes]  -> prints LP minima of T1 and MON; saves families to fam_n.npy"""
import sys, numpy as np
from math import comb
from scipy.optimize import linprog
n, ns = int(sys.argv[1]), int(sys.argv[2]); mt = int(sys.argv[3]) if len(sys.argv) > 3 else 5; N = n+1
t = 2/3; lam = 1+2*t
def c1(k): return (-1)**k*(lam**k-1) + (2*t if k % 2 else 0)
idx = {(k, e): i for i, (k, e) in enumerate((k, e) for k in range(n+1) for e in (0, 1))}; nv = len(idx)
Ntype = {(k, e): comb(n, k)*3**k*3**e for (k, e) in idx}
def fR(r, l):
    v = np.zeros(nv)
    for k in range(r+1):
        for e in range(l+1): v[idx[k, e]] += comb(r, k)/comb(n, k)
    return v/2**(r+l)
def base_constraints():
    Aeq, beq, Aub, bub = [], [], [], []
    v = np.zeros(nv); v[idx[0, 0]] = 1; Aeq.append(v); beq.append(1)
    for r in range(n+1):
        for l in (0, 1):
            Aeq.append(fR(r, l) - fR(n-r, 1-l)); beq.append(0)
    for r in range(n+1):
        for l in (0, 1):
            for tau in range(r+1):
                for lt in range(l+1):
                    v = np.zeros(nv)
                    for r2 in range(r+1):
                        for i in range(min(tau, r2)+1):
                            cnt = comb(tau, i)*comb(r-tau, r2-i)
                            if cnt == 0: continue
                            for l2 in range(l+1):
                                v += (-1)**(i + (l2 if lt else 0))*cnt*fR(r2, l2)
                    Aub.append(-v/2**(r+l)); bub.append(0)
            v = np.zeros(nv)
            for k in range(r+1):
                for e in range(l+1): v[idx[k, e]] += (-1)**(k+e)*comb(r, k)/comb(n, k)*2**(r+l)/2**(r+l)
            Aub.append(-v); bub.append(0)
    return Aeq, beq, Aub, bub
def objectives():
    P = []
    for k in range(n+1):
        v = np.zeros(nv)
        for r in range(n+1):
            v += comb(n, r)*sum((-1)**i*comb(r, i)*comb(n-r, k-i) for i in range(k+1))*fR(r, 0)
        P.append(v/2**n)
    return sum(c1(k)*P[k] for k in range(n+1)), sum(c1(k)*(n+2*k)*P[k] for k in range(n+1)), P
def families(ns, seed=0):
    paulis = [(x, z) for x in range(2**N) for z in range(2**N) if (x | z) != 0]
    X = np.array([p[0] for p in paulis]); Z = np.array([p[1] for p in paulis])
    pc = np.vectorize(lambda a: bin(a).count('1'))
    ANTI = (pc((X[:, None] & Z[None, :]) ^ (Z[:, None] & X[None, :])) % 2 == 1)
    S = X | Z; TY = np.array([idx[(bin(s & (2**n-1)).count('1'), (s >> n) & 1)] for s in S])
    rng = np.random.default_rng(seed); fams = set()
    for _ in range(ns):
        allowed = rng.choice(nv, size=rng.integers(1, mt+1), replace=False)
        pri = np.where(np.isin(TY, allowed), 1.0, 0.0) + rng.random(len(TY))
        fam = []; ok = np.ones(len(TY), bool)
        for i in np.argsort(-pri):
            if ok[i]: fam.append(i); ok &= ANTI[i]
        fams.add(tuple(np.bincount(TY[fam], minlength=nv)))
    return [np.array(f) for f in fams]
if __name__ == '__main__':
    Aeq, beq, Aub, bub = base_constraints(); oT1, oMON, P = objectives()
    TYN = np.array([Ntype[k] for k in idx])
    F = families(ns)
    for f in F: Aub.append(f/TYN); bub.append(1)
    np.save(f'fam_{n}.npy', np.array(F))
    for name, obj in [('T1', oT1), ('MON', oMON)]:
        r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
        print(f'n={n} fams={len(F)} LP min {name} = {r.fun:+.6e}', {k: round(r.x[i], 4) for k, i in idx.items()}, flush=True)
