"""Column(constraint)-generation version of lpac.py: symmetrised qubit LP for T1 / MON with anticommuting-family
cuts found by separation (randomised greedy max-weight anticommuting clique, weights = LP solution per type).
usage: lpcg.py n which iters  (which in T1, MON)"""
import sys, numpy as np
from math import comb
from scipy.optimize import linprog
n, which, iters = int(sys.argv[1]), sys.argv[2], int(sys.argv[3]); N = n+1
t = 2/3; lam = 1+2*t
def c1(k): return (-1)**k*(lam**k-1) + (2*t if k % 2 else 0)
idx = {(k, e): i for i, (k, e) in enumerate((k, e) for k in range(n+1) for e in (0, 1))}; nv = len(idx)
Ntype = {(k, e): comb(n, k)*3**k*3**e for (k, e) in idx}
def sigma(r, l):
    v = np.zeros(nv)
    for k in range(r+1):
        for e in range(l+1): v[idx[k, e]] += comb(r, k)/comb(n, k)
    return v
def fR(r, l): return sigma(r, l)/2**(r+l)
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
            for e in range(l+1): v[idx[k, e]] += (-1)**(k+e)*comb(r, k)/comb(n, k)
        Aub.append(-v); bub.append(0)
P = []
for k in range(n+1):
    v = np.zeros(nv)
    for r in range(n+1):
        v += comb(n, r)*sum((-1)**i*comb(r, i)*comb(n-r, k-i) for i in range(k+1))*fR(r, 0)
    P.append(v/2**n)
obj = sum(c1(k)*P[k] for k in range(n+1)) if which == 'T1' else sum(c1(k)*(n+2*k)*P[k] for k in range(n+1))
paulis = [(x, z) for x in range(2**N) for z in range(2**N) if (x | z) != 0]
X = np.array([p[0] for p in paulis]); Z = np.array([p[1] for p in paulis])
pc = np.vectorize(lambda a: bin(a).count('1'))
ANTI = (pc((X[:, None] & Z[None, :]) ^ (Z[:, None] & X[None, :])) % 2 == 1)
S = X | Z; TY = [idx[(bin(s & (2**n-1)).count('1'), (s >> n) & 1)] for s in S]
TYN = np.array([Ntype[k] for k in idx])
rng = np.random.default_rng(1); cuts = set()
def separate(Asol, tries=400):
    w = Asol[TY]/TYN[TY]; best = (0, None)
    for _ in range(tries):
        order = np.argsort(-(w*(1+0.5*rng.random(len(w))) + 1e-9*rng.random(len(w))))
        fam = []; ok = np.ones(len(w), bool)
        for i in order:
            if ok[i] and w[i] > 0:
                fam.append(i); ok &= ANTI[i]
        val = w[fam].sum()
        if val > best[0]: best = (val, fam)
    return best
for it in range(iters):
    Aub2 = Aub + [list(c) for c, _ in cuts]; bub2 = bub + [1]*len(cuts)
    r = linprog(obj, A_ub=np.array(Aub2), b_ub=np.array(bub2), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
    val, fam = separate(r.x)
    print(f'it {it}: LP min {which} = {r.fun:+.6f}  cuts={len(cuts)}  most violated family weight {val:.4f}', flush=True)
    if val <= 1+1e-9: break
    v = np.zeros(nv)
    for i in fam: v[TY[i]] += 1/TYN[TY[i]]
    key = tuple(np.round(v, 12)); cuts.add((key, None)) if False else None
    cuts = set(list(cuts) + [(tuple(v), 0)])
    cuts = {(c, 0) for c, _ in cuts}
print('final', which, n, r.fun)
print('LP solution A[k,e]:', {k: round(r.x[i], 4) for k, i in idx.items()})
