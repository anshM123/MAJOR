"""Numerical checks of every step in PROOF.md (agentSTAR).  run: python3 -I proofchk.py"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(1, os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '../agentCCKW')))
import numpy as np, itertools
from slib import *
from vplane import Vq, Vcoarse, steer, blM
from roof import roof
rng = np.random.default_rng(2026)
def Vroof(s):  # lower bound on V (roof upper bound)
    P = psi_of_sigma(s); R, _ = roof(s/np.trace(s).real, 3, rng=rng, starts=3); return np.trace(s).real**2*(Tval(psi_of_sigma(s/np.trace(s).real)) - R)
def randsig(rk, d=3):
    G = rng.standard_normal((2*d, rk)) + 1j*rng.standard_normal((2*d, rk)); s = G @ G.conj().T; return s/np.trace(s).real
out = []
# ---- Step I: identity T = F_B + F_C (all r) and Prop 1 (rank <= 2)
err = 0; worst1 = -9; worst2 = -9; worstV = -9
for t in range(200):
    r = rng.integers(1, 7); P = rand_psi(r, rng)
    FB = sum(np.linalg.norm(tau(P, p))**2 for p in PL); Q = P.transpose(0, 2, 1)
    FC = sum(np.linalg.norm(tau(Q, (c, c2)))**2 for c in range(r) for c2 in range(c+1, r))
    err = max(err, abs(Tval(P) - FB - FC))
    if r == 2:
        worst1 = max(worst1, lhs(P) - FB); worst2 = max(worst2, conc(Q, (0, 1))**2 - FC)
for t in range(15):
    P = rand_psi(2, rng); s = sigma(P); Q = P.transpose(0, 2, 1)
    worstV = max(worstV, lhs(P) - (Tval(P) - conc(Q, (0, 1))**2))
print(f'Step I   (T = F_B + F_C, 200 states r=1..6): max err {err:.1e}')
print(f'Step P1  (r=2): max[sumC2 - F_B] = {worst1:.2e} (<=0), max[C(rho_LC)^2 - F_C] = {worst2:.2e} (<=0), max[sumC2 - (T - C_LC^2)] = {worstV:.2e} (<=0)')
# V = T - C(rho_LC)^2 for r = 2 (Wootters):  compare with roof optimisation
dv = []
for t in range(5):
    P = rand_psi(2, rng); s = sigma(P); Q = P.transpose(0, 2, 1)
    dv.append((Tval(P) - conc(Q, (0, 1))**2) - Vroof(s))
print(f'Step P1b (r=2): [T - C_LC^2] - V_found in [{min(dv):.1e}, {max(dv):.1e}]  (>= 0 up to optimiser error: V_found is a lower bound)')
# ---- Step P2: support in L x F (generic 2-dim F): sum_pi C^2 = C(sigma_F)^2 (Cauchy-Binet), V(sigma) = Vq(sigma_F) >= C^2
e1 = 0; e2 = 9; e3 = 0
for t in range(100):
    F = np.linalg.qr(rng.standard_normal((3, 2)) + 1j*rng.standard_normal((3, 2)))[0]
    s4 = randsig(rng.integers(1, 5), d=2); K = np.kron(np.eye(2), F); s = K @ s4 @ K.conj().T
    P = psi_of_sigma(s); e1 = max(e1, abs(lhs(P) - C4(s4)**2)); e2 = min(e2, Vq(s4) - C4(s4)**2)
    # Cauchy-Binet for minors of the isometry
    e3 = max(e3, abs(sum(abs(np.linalg.det(F[list(p), :]))**2 for p in PL) - 1))
print(f'Step P2  (sigma on L x F): max|sumC2 - C(sigma_F)^2| = {e1:.1e};  sum_pi|det F_pi|^2 - 1: {e3:.1e};  min[Vq - C^2] (OV) = {e2:.2e}')
# ---- Step K: filter formula C((1xK) s (1xK)^+) = sqrt(det KK^+) C(s_{n perp}), n = kernel of K
ek = 0
for t in range(100):
    s = randsig(rng.integers(1, 7)); K = rng.standard_normal((2, 3)) + 1j*rng.standard_normal((2, 3))
    n = np.linalg.svd(K)[2][-1].conj()  # K n = 0
    Fp = np.linalg.qr(np.column_stack([n, np.eye(3)]))[0][:, 1:3]
    KK = np.kron(np.eye(2), K); lhsK = C4(KK @ s @ KK.conj().T); rhsK = np.sqrt(np.real(np.linalg.det(K @ K.conj().T)))*C4(compF(s, Fp))
    ek = max(ek, abs(lhsK - rhsK))
print(f'Step K   (kernel/filter formula): max error {ek:.1e}')
# ---- Step F: forest weights (general d) : vertex sums = 1 and m_a/x_b + m_b/x_a <= 1 on tree edges
def tree_weights(d, edges, m):
    adj = {a: [] for a in range(d)}
    for a, b in edges: adj[a].append(b); adj[b].append(a)
    def side_mass(a, b):  # mass of component containing b after deleting edge (a,b)
        seen = {a, b}; st = [b]; tot = 0
        while st:
            v = st.pop(); tot += m[v]
            for w in adj[v]:
                if w not in seen: seen.add(w); st.append(w)
        return tot
    comp_mass = {}
    for a in range(d):
        seen = {a}; st = [a]; tot = 0
        while st:
            v = st.pop(); tot += m[v]
            for w in adj[v]:
                if w not in seen: seen.add(w); st.append(w)
        comp_mass[a] = tot
    x = {}
    for a, b in edges:
        x[(a, b, a)] = side_mass(a, b)/(comp_mass[a] - m[a]); x[(a, b, b)] = side_mass(b, a)/(comp_mass[b] - m[b])
    return x
wv = 0; wc = -9
for t in range(3000):
    d = rng.integers(3, 8); m = rng.random(d)**3; m /= m.sum()
    # random forest: random spanning tree, then delete some edges
    perm = rng.permutation(d); edges = []
    for i in range(1, d):
        j = rng.integers(0, i); edges.append(tuple(sorted((perm[i], perm[j]))))
    edges = [e for e in edges if rng.random() < 0.8] or edges[:1]
    x = tree_weights(d, edges, m)
    for a in range(d):
        inc = [x[(e[0], e[1], a)] for e in edges if a in e]
        if inc: wv = max(wv, abs(sum(inc) - 1))
    for a, b in edges: wc = max(wc, m[a]/x[(a, b, b)] + m[b]/x[(a, b, a)] - 1)
print(f'Step F1  (forest weights, 3000 random forests d=3..7): max|vertex sum - 1| = {wv:.1e}; max[m_a/x_b + m_b/x_a - 1] = {wc:.2e} (<=0)')
# Step F2: full chain for d = 3 with the tree omitting the plane of smallest C:  V >= sum_tree V(sigma_pi)/p_pi >= sum_tree C^2/p_pi*x_a x_b >= sum_tree C_pi^2
mins = []
for t in range(12):
    s = randsig(rng.integers(1, 7)); P = psi_of_sigma(s); Cs = [conc(P, p) for p in PL]
    m = np.real(np.diag(np.einsum('lalb->ab', s.reshape(2, 3, 2, 3))))
    k = int(np.argmin(Cs)); edges = [PL[i] for i in range(3) if i != k]
    x = tree_weights(3, edges, m); chain = []; Es = []
    for (a, b) in edges:
        Kd = np.zeros((2, 3)); Kd[0, a] = np.sqrt(x[(a, b, a)]); Kd[1, b] = np.sqrt(x[(a, b, b)])
        KK = np.kron(np.eye(2), Kd); sp = KK @ s @ KK.T; pp = np.real(np.trace(sp)); Es.append(Kd.T @ Kd)
        chain.append((Vq(sp)/pp, C4(sp)**2/pp, Cs[PL.index((a, b))]**2))
    Es.append(np.eye(3) - sum(Es))  # remaining weight (zero here)
    c = np.array(chain).sum(0); Vb = Vcoarse(s, Es[:2]) + c[0]
    mins.append((Vroof(s) - Vb, c[0] - c[1], c[1] - c[2], np.linalg.norm(Es[-1])))
mins = np.array(mins)
print(f'Step F2  (d=3, tree omitting min-C plane, 12 states): min[V_found - branching bound] = {mins[:,0].min():.1e} (>= -opt.err); min[sum Vq/p - sum C^2/p] = {mins[:,1].min():.1e}; min[sum C^2/p (filtered) - sum_tree C_pi^2] = {mins[:,2].min():.1e}; max|sum K^+K - I| = {mins[:,3].max():.1e}')
# Step F3: corollary V >= sumC2 - min C^2 on random states
w = 9
for t in range(12):
    s = randsig(rng.integers(1, 7)); P = psi_of_sigma(s); Cs = [conc(P, p) for p in PL]
    w = min(w, Vroof(s) - (sum(c*c for c in Cs) - min(Cs)**2))
print(f'Step F3  min[V_found - (sumC2 - min C^2)] = {w:.2e} (>= 0)')
# ---- Step S: single-direction bound V >= h(e)/(1-p(e)) + V2(e)
w = 9
for t in range(10):
    s = randsig(rng.integers(1, 7)); P = psi_of_sigma(s); e = rng.standard_normal(3) + 1j*rng.standard_normal(3); e /= np.linalg.norm(e)
    Fp = np.linalg.qr(np.column_stack([e, np.eye(3)]))[0][:, 1:3]; sF = compF(s, Fp); pF = np.real(np.trace(sF))
    w = min(w, Vroof(s) - (C4(sF)**2/pF + V2e(P, e)))
print(f'Step S   min[V_found - (h(e)/(1-p(e)) + V2(e))] = {w:.2e} (>= -opt.err)')
# ---- Step L: l-shift invariance of V and convexity of sum C^2 along the shift
SIG = [np.array([[0, 1], [1, 0]]), np.array([[0, -1j], [1j, 0]]), np.diag([1., -1])]
dd = []; cv = -9
for t in range(5):
    s = randsig(rng.integers(3, 7)); rB = np.einsum('lalb->ab', s.reshape(2, 3, 2, 3))
    dl = rng.standard_normal(3); D = 0.5*np.kron(sum(dl[i]*SIG[i] for i in range(3)), rB)
    tmax = 1/np.max(np.abs(np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(s + 1e-12*np.eye(6)), np.linalg.solve(np.linalg.cholesky(s + 1e-12*np.eye(6)), D).conj().T))))
    t1 = 0.5*tmax; s1 = s + t1*D
    dd.append(Vroof(s1) - Vroof(s))
    f = lambda u: lhs(psi_of_sigma(s + u*D))
    for u in np.linspace(-0.9*tmax, 0.9*tmax, 9)[1:-1]:
        h = 0.05*tmax; cv = max(cv, 2*f(u) - f(u-h) - f(u+h))
print(f'Step L   V(shifted) - V(original) in [{min(dd):.1e}, {max(dd):.1e}] (= 0 up to optimiser error);  max midpoint-concavity defect of sumC2 = {cv:.1e} (<= 0 means convex)')
