"""U(d)-twirled ('coarse') LP for the 3-site star with sites of dim d = 2^m: variables A[s1,s2,s3,l] (s_g = site g traceless-part
present), constraints: purity across site-level bipartitions (pure Psi), shadow-type positivity not used, anticommuting families
of the (3m+1)-qubit Pauli group twirled over U(2^m) per site (count/(d^2-1) per non-identity site).  usage: lpcoarse.py m ns"""
import sys, itertools, numpy as np
from scipy.optimize import linprog
m, ns = int(sys.argv[1]), int(sys.argv[2]); d = 2**m; NQ = 3*m+1
types = list(itertools.product((0, 1), (0, 1), (0, 1), (0, 1))); idx = {ty: i for i, ty in enumerate(types)}; nv = 16
TYN = np.array([np.prod([(d*d-1) if s else 1 for s in ty[:3]])*(3 if ty[3] else 1) for ty in types], float)
def fR(S, l):   # Tr rho_R^2, R = sites S (+L)
    v = np.zeros(nv)
    for ty in types:
        if all((not ty[g]) or (g in S) for g in range(3)) and (ty[3] <= l): v[idx[ty]] = 1
    return v/(d**len(S)*2**l)
Aeq, beq, Aub, bub = [], [], [], []
v = np.zeros(nv); v[idx[(0, 0, 0, 0)]] = 1; Aeq.append(v); beq.append(1)
for S in itertools.chain.from_iterable(itertools.combinations(range(3), s) for s in range(4)):
    for l in (0, 1):
        Sc = tuple(g for g in range(3) if g not in S); Aeq.append(fR(S, l) - fR(Sc, 1-l)); beq.append(0)
obj = 0.25*(sum(fR((k,), 0) for k in range(3)) - 2*sum(fR(p, 0) for p in [(0, 1), (0, 2), (1, 2)]) + 3*fR((0, 1, 2), 0))
P_all = [(x, z) for x in range(2**NQ) for z in range(2**NQ) if (x | z)]
X = np.array([p[0] for p in P_all], dtype=np.int64); Z = np.array([p[1] for p in P_all], dtype=np.int64)
def ty_of(x, z):
    s = x | z; return idx[tuple([1 if (s >> (g*m)) & (2**m-1) else 0 for g in range(3)] + [(s >> (3*m)) & 1])]
TY = np.array([ty_of(x, z) for x, z in P_all])
def popcount(a):
    c = np.zeros_like(a)
    for b in range(NQ): c += (a >> b) & 1
    return c
rng = np.random.default_rng(0); fams = set()
for it in range(ns):
    allowed = rng.choice(nv, size=rng.integers(1, 5), replace=False)
    pri = np.where(np.isin(TY, allowed), 1.0, 0.0) + rng.random(len(TY))
    ok = np.ones(len(TY), bool); fam = []
    for i in np.argsort(-pri):
        if ok[i]: fam.append(i); ok &= (popcount((X & Z[i]) ^ (Z & X[i])) % 2 == 1)
    fams.add(tuple(np.bincount(TY[fam], minlength=nv)))
for f in fams: Aub.append(np.array(f)/TYN); bub.append(1)
r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
print(f'coarse LP star, site dim {d}, families {len(fams)}: min = {r.fun:+.6e}', {types[i]: round(r.x[i], 4) for i in range(nv) if r.x[i] > 1e-9})
