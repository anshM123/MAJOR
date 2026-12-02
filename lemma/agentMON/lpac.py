"""Symmetrised LP relaxation of T1 / MON for qubits (d = 2), in the purified picture:
pure Psi on N = n+1 qubits (sites 0..n-1 and L = qubit n).  Variables A[k,e] = sum of <P>^2 over Paulis with
support exactly a k-subset of [n] on the sites, and L-part identity (e=0) or not (e=1)  (S_n x LU symmetrised).
Constraints: purity (MacWilliams, pure), pattern positivity of every marginal, shadow (spin-flip) positivity,
and (optional) anticommuting-family bounds  sum_{P in family} <P>^2 <= 1  (twirled to type counts).
usage: lpac.py n [nfam]   (nfam = number of random anticommuting families; 0 = none)"""
import sys, itertools, numpy as np
from math import comb
from scipy.optimize import linprog
n = int(sys.argv[1]); nfam = int(sys.argv[2]) if len(sys.argv) > 2 else 0; N = n+1
t = 2/3; lam = 1+2*t
def c1(k): return (-1)**k*(lam**k-1) + (2*t if k % 2 else 0)
idx = {(k, e): i for i, (k, e) in enumerate((k, e) for k in range(n+1) for e in (0, 1))}; nv = len(idx)
Ntype = {(k, e): comb(n, k)*3**k*3**e for (k, e) in idx}
def sigma(r, l):   # vector: sum_{supp subset R} A_P, R = r sites + (L if l)
    v = np.zeros(nv)
    for k in range(r+1):
        for e in range(l+1): v[idx[k, e]] += comb(r, k)/comb(n, k)
    return v
def fR(r, l): return sigma(r, l)/2**(r+l)        # Tr rho_R^2
Aeq, beq, Aub, bub = [], [], [], []
v = np.zeros(nv); v[idx[0, 0]] = 1; Aeq.append(v); beq.append(1)
for r in range(n+1):
    for l in (0, 1):
        Aeq.append(fR(r, l) - fR(n-r, 1-l)); beq.append(0)
# pattern positivity of marginal R=(r,l), pattern T with tau sites of [n] in T (tau<=r) and lt=[L in T] (lt<=l)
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
                            sgn = (-1)**(i + (l2 if lt else 0))
                            v += sgn*cnt*fR(r2, l2)
                Aub.append(-v/2**(r+l)); bub.append(0)
        # shadow: sum_{supp in R} (-1)^{|supp|} A_P >= 0
        v = np.zeros(nv)
        for k in range(r+1):
            for e in range(l+1): v[idx[k, e]] += (-1)**(k+e)*comb(r, k)/comb(n, k)
        Aub.append(-v); bub.append(0)
# objective: Phi1 or MON in terms of f(R subset [n])
def Pk():   # aggregated pattern law of C = Tr_L: P_k = 2^-n sum_r C(n,r) K_k(r) f(r,0)
    rows = []
    for k in range(n+1):
        v = np.zeros(nv)
        for r in range(n+1):
            Kk = sum((-1)**i*comb(r, i)*comb(n-r, k-i) for i in range(k+1))
            v += comb(n, r)*Kk*fR(r, 0)
        rows.append(v/2**n)
    return rows
P = Pk()
objT1 = sum(c1(k)*P[k] for k in range(n+1)); objMON = sum(c1(k)*(n+2*k)*P[k] for k in range(n+1))
# anticommuting families: Paulis as (x,z) bit-vectors of length N
def anti(p, q): return (bin((p[0] & q[1]) ^ (p[1] & q[0])).count('1')) % 2 == 1
paulis = [(x, z) for x in range(2**N) for z in range(2**N) if (x | z) != 0]
def ptype(p):
    s = p[0] | p[1]; return (bin(s & (2**n-1)).count('1'), (s >> n) & 1)
rng = np.random.default_rng(0); fams = set()
for f in range(nfam):
    order = rng.permutation(len(paulis)); fam = []
    types = sorted(set(ptype(p) for p in paulis)); allowed = set(types[i] for i in rng.choice(len(types), size=rng.integers(1, 4), replace=False))
    for sweep in (0, 1):
        for i in order:
            p = paulis[i]
            if (sweep == 1 or ptype(p) in allowed) and all(anti(p, q) for q in fam): fam.append(p)
    cnt = {}
    for p in fam: cnt[ptype(p)] = cnt.get(ptype(p), 0) + 1
    fams.add(tuple(sorted(cnt.items())))
for fam in fams:
    v = np.zeros(nv)
    for (ty, m) in fam: v[idx[ty]] += m/Ntype[ty]
    Aub.append(v); bub.append(1)
res = {}
for name, obj in [('T1', objT1), ('MON', objMON)]:
    r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*nv, method='highs')
    res[name] = r.fun if r.status == 0 else r.message
print(f'n={n} families={len(fams)}: LP min T1 = {res["T1"]}, LP min MON = {res["MON"]}')
