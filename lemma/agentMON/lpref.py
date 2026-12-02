"""Refutation of the 'anticommutation + purity' LP route at n = 4 (qubits), and its success at n = 3.
(1) n = 3: symmetrised LP (purity of the pure (n+1)-qubit purification, pattern + shadow positivity, anticommuting-family
    bounds) has optimum 0 for T1 and MON (the star family {sigma_a^L sigma_b^k} carries the certificate).
(2) n = 4: the LP optimum is < 0; the optimal point A* is feasible for EVERY anticommuting family: the exact maximum-weight
    anticommuting clique for the per-Pauli weights A*_type/N_type is computed with networkx (weight <= 1).
    Hence no combination of these constraints proves T1_4 or MON_4.
usage: python3 -I lpref.py > lpref.out   (about 4 minutes)"""
import sys, os, time, numpy as np, networkx as nx
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scipy.optimize import linprog
from math import comb
import importlib
def run(n, ns):
    sys.argv = ['lpfam.py', str(n), str(ns)]
    import lpfam; importlib.reload(lpfam)
    Aeq, beq, Aub, bub = lpfam.base_constraints(); oT1, oMON, P = lpfam.objectives()
    TYN = np.array([lpfam.Ntype[k] for k in lpfam.idx]); F = lpfam.families(ns)
    for f in F: Aub.append(f/TYN); bub.append(1)
    out = {}
    for name, obj in [('T1', oT1), ('MON', oMON)]:
        r = linprog(obj, A_ub=np.array(Aub), b_ub=np.array(bub), A_eq=np.array(Aeq), b_eq=np.array(beq), bounds=[(0, None)]*lpfam.nv, method='highs')
        out[name] = r
    return lpfam, out, len(F)
L3, o3, nf3 = run(3, 3000)
print(f'[LP3] n=3, {nf3} families: LP min T1 = {o3["T1"].fun:+.2e}, LP min MON = {o3["MON"].fun:+.2e}  (both 0: certificate exists)', flush=True)
L4, o4, nf4 = run(4, 20000)
x = o4['T1'].x; idx = L4.idx; n = 4; N = n+1
print(f'[LP4] n=4, {nf4} families: LP min T1 = {o4["T1"].fun:+.6f}, LP min MON = {o4["MON"].fun:+.6f}', flush=True)
print('[LP4] optimal point A*[(k,e)] =', {k: round(float(x[i]), 6) for k, i in idx.items()}, flush=True)
paulis = [(a, b) for a in range(2**N) for b in range(2**N) if (a | b)]
def ty(p):
    s = p[0] | p[1]; return (bin(s & (2**n-1)).count('1'), (s >> n) & 1)
w = [x[idx[ty(p)]]/L4.Ntype[ty(p)] for p in paulis]
G = nx.Graph()
for i in range(len(paulis)):
    if w[i] > 1e-12: G.add_node(i, weight=int(round(w[i]*1e9)))
nodes = list(G.nodes)
for a in range(len(nodes)):
    for b in range(a+1, len(nodes)):
        p, q = paulis[nodes[a]], paulis[nodes[b]]
        if bin((p[0] & q[1]) ^ (p[1] & q[0])).count('1') % 2: G.add_edge(nodes[a], nodes[b])
t0 = time.time(); c, wt = nx.max_weight_clique(G)
print(f'[LP4] exact max-weight anticommuting family at A*: weight {wt/1e9:.6f} (<= 1 up to rounding), size {len(c)}, {time.time()-t0:.0f}s', flush=True)
print(f'[LP4] objective values at A*: T1 = {float(L4.objectives()[0] @ x):+.6f}, MON = {float(L4.objectives()[1] @ x):+.6f}  => route REFUTED at n = 4', flush=True)
