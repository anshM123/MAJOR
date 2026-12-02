"""LP certificate search for the 3-site star P2 >= 3 P3 (rank-2 C) with sites of dimension 2^m (each site = m qubits),
in the purified picture: pure Psi on 3m qubits + qubit L.  Variables A[type] = sum of <P>^2 over Paulis of a type,
type = (t_1,t_2,t_3, l): t_g = number of non-identity qubits of site g (0..m), l = [L-part non-identity].
(Symmetrised over U(2)^{3m+1} and the permutations inside each site; exact for LU-invariant objectives.)
Constraints: purity of every bipartition (pure Psi), shadow positivity of every marginal, anticommuting families.
usage: lpstar.py m nsamples [obj]   obj in {star, T1, MON}   (T1/MON use the 3 sites as sites of dim 2^m)"""
import sys, itertools, numpy as np
from math import comb
from scipy.optimize import linprog
m, ns = int(sys.argv[1]), int(sys.argv[2]); objname = sys.argv[3] if len(sys.argv) > 3 else 'star'
NQ = 3*m+1; t = 2/3; lam = 1+2*t
def c1(k): return (-1)**k*(lam**k-1) + (2*t if k % 2 else 0)
types = [ty for ty in itertools.product(range(m+1), range(m+1), range(m+1), (0, 1))]
idx = {ty: i for i, ty in enumerate(types)}; nv = len(types)
def Ntype(ty): return np.prod([comb(m, tg)*3**tg for tg in ty[:3]])*(3 if ty[3] else 1)
TYN = np.array([Ntype(ty) for ty in types], float)
def frac_inside(ty, r, l):   # fraction of Paulis of type ty with support inside R (r_g qubits of site g, L if l)
    f = 1.0
    for tg, rg in zip(ty[:3], r): f *= comb(rg, tg)/comb(m, tg)
    if ty[3] and not l: f = 0
    return f
def sig(r, l):
    return np.array([frac_inside(ty, r, l) for ty in types])
def fR(r, l): return sig(r, l)/2**(sum(r)+l)       # Tr rho_R^2
Aeq, beq, Aub, bub = [], [], [], []
v = np.zeros(nv); v[idx[(0, 0, 0, 0)]] = 1; Aeq.append(v); beq.append(1)
for r in itertools.product(range(m+1), repeat=3):
    for l in (0, 1):
        rc = tuple(m-x for x in r)
        Aeq.append(fR(r, l) - fR(rc, 1-l)); beq.append(0)
        # shadow positivity: sum_{supp in R} (-1)^{|supp|} <P>^2 >= 0 (spin-flipped marginal is PSD)
        w = np.zeros(nv)
        for i, ty in enumerate(types):
            if frac_inside(ty, r, l) > 0: w[i] = (-1)**(sum(ty[:3])+ty[3])*frac_inside(ty, r, l)
        Aub.append(-w); bub.append(0)
# objective in terms of site-level purities f(S) (S subset of the 3 sites, whole sites)
def fS(S): return fR(tuple(m if g in S else 0 for g in range(3)), 0)
if objname == 'star':
    obj = 0.25*(sum(fS({k}) for k in range(3)) - 2*sum(fS({i, j}) for i, j in [(0, 1), (0, 2), (1, 2)]) + 3*fS({0, 1, 2}))
else:
    n = 3; P = []
    for k in range(n+1):
        vv = np.zeros(nv)
        for S in itertools.chain.from_iterable(itertools.combinations(range(3), s) for s in range(4)):
            Kk = sum((-1)**len(set(S) & set(T)) for T in itertools.combinations(range(3), k))
            vv += Kk*fS(set(S))
        P.append(vv/2**n)
    d = 2**m
    obj = sum(c1(k)*P[k] for k in range(n+1)) if objname == 'T1' else sum(c1(k)*((d-1)*n+2*k)*P[k] for k in range(n+1))
# anticommuting families on NQ qubits; qubit order: site0 (m), site1 (m), site2 (m), L
def ptype(x, z):
    s = x | z; out = []
    for g in range(3): out.append(bin((s >> (g*m)) & (2**m-1)).count('1'))
    out.append((s >> (3*m)) & 1); return idx[tuple(out)]
P_all = [(x, z) for x in range(2**NQ) for z in range(2**NQ) if (x | z)]
X = np.array([p[0] for p in P_all], dtype=np.int64); Z = np.array([p[1] for p in P_all], dtype=np.int64)
TY = np.array([ptype(x, z) for x, z in P_all])
rng = np.random.default_rng(0)
def popcount(a):
    c = np.zeros_like(a)
    for b in range(NQ): c += (a >> b) & 1
    return c
fams = set()
for it in range(ns):
    allowed = rng.choice(nv, size=rng.integers(1, 5), replace=False)
    pri = np.where(np.isin(TY, allowed), 1.0, 0.0) + rng.random(len(TY))
    ok = np.ones(len(TY), bool); fam = []
    for i in np.argsort(-pri):
        if ok[i]:
            fam.append(i)
            ok &= (popcount((X & Z[i]) ^ (Z & X[i])) % 2 == 1)
    fams.add(tuple(np.bincount(TY[fam], minlength=nv)))
for f in fams:
    Aub.append(np.array(f)/TYN); bub.append(1)
r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
print(f'm={m} (site dim {2**m}) obj={objname} families={len(fams)}: LP min = {r.fun:+.6e}', flush=True)
np.save(f'lpstar_fams_m{m}.npy', np.array(sorted(fams)))
# ---- constraint generation: weighted randomised greedy separation
if len(sys.argv) > 4:
    iters = int(sys.argv[4]); cuts = [np.array(f)/TYN for f in fams]
    for itc in range(iters):
        r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
        w = r.x[TY]/TYN[TY]; best = (0, None)
        for trial in range(300):
            noise = rng.random(len(TY))
            pri = w*(1 + (trial % 10)*0.15*noise) + 1e-6*noise
            ok = np.ones(len(TY), bool); fam = []; tot = 0
            for i in np.argsort(-pri):
                if ok[i] and w[i] > 1e-12:
                    fam.append(i); tot += w[i]; ok &= (popcount((X & Z[i]) ^ (Z & X[i])) % 2 == 1)
            if tot > best[0]: best = (tot, fam)
        print(f'  CG {itc}: LP {r.fun:+.6e}  best family weight {best[0]:.5f}', flush=True)
        if best[0] <= 1 + 1e-7: break
        Aub.append(np.bincount(TY[best[1]], minlength=nv)/TYN); bub.append(1)
    print('final LP', r.fun, {types[i]: round(r.x[i], 4) for i in range(nv) if r.x[i] > 1e-7})
