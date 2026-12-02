"""Extra edge-case checks: TPA threshold points (agentTPA .npy data, evaluated with my code), Lemma 1 certificate
away from b ~ c, OVR Prop 5 diagonal entries, equality manifolds, zero energies, complex phases."""
import numpy as np, itertools, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a4lib import *
HERE = os.path.dirname(os.path.abspath(__file__))
rng = np.random.default_rng(5)

print("== [THR] agentTPA threshold points (rows = phi0, phi1, chi0, chi1; normalised here) ==")
def schmidt_min(v): return np.linalg.svd(v.reshape(2,2), compute_uv=False)[-1]
for f, tl in [('cx_P1_tpa_m2_d2_t1.000.npy', [1.0, 0.99]), ('cx_P1_tpa_m2_d2_t0.990.npy', [0.99, 0.985]),
              ('thr_m2_d2_t0.9900.npy', [0.99]), ('thr_m2_d2_t0.9850.npy', [0.985, 0.98]), ('cx_exact_t1.npy', [1.0])]:
    X = np.load(os.path.join(HERE, '..', 'agentTPA', f), allow_pickle=False).astype(complex)
    vs = [nrm(r) for r in X]
    sm = [schmidt_min(v) for v in vs]
    for t in tl:
        g = gaps(*vs, t, 2, 2)
        print("%-28s t=%.3f  P1 gap %+.3e  Pk %+.3e  O1 %+.3e   min Schmidt coeffs (phi0,phi1,chi0,chi1) = %s" % (f, t, g['P1'], g['Pk'], g['O1'], ' '.join('%.1e' % s for s in sm)))

print("\n== [L1b] Lemma 1 certificate norms, |<b|c>| <= 0.99 (no ill-conditioning) ==")
def wedge(x, y): return np.sqrt(max(0, 1 - abs(np.vdot(x,y))**2))
w = -9
for trial in range(20000):
    d = 2 + trial % 3; t = rng.uniform(0.01, 1)
    a, b, c = randvec(d), randvec(d), randvec(d)
    r = np.vdot(b, c)
    if abs(r) > 0.99: continue
    ab, ac = np.vdot(a, b), np.vdot(a, c)
    v1 = (ab*r - ac)/(1-abs(r)**2)*(b - r.conjugate()*c); v2 = (ab - ac*r.conjugate())/(1-abs(r)**2)*(c - r*b)
    w = max(w, np.linalg.norm(v1) - wedge(a, b), np.linalg.norm(v2) - wedge(a, c))
print("max ||v1|| - ||a^b||, ||v2|| - ||a^c||: %.1e" % w)

print("\n== [P5d] OVR Prop 5: the 4x4 diagonal at (01),(01) is (1+t)(1+e01)-1, not e01 (cosmetic; X-state formula unaffected) ==")
m, d, t = 2, 2, 2/3; vs = [randvec(4) for _ in range(4)]
e0 = np.eye(2)[0]; e1 = np.eye(2)[1]
u0 = np.kron(e0, vs[0]); v1 = np.kron(e1, vs[3])
T = pair(u0, v1, 3, 2); A0101 = (ip(T, Gop(T, t, 3)) - ip(T, T)).real
e01 = energy(vs[0], vs[3], t, 2, 2)
print("A_(01),(01) = %.6f ; e01 = %.6f ; (1+t)(1+e01)-1 = %.6f" % (A0101, e01, (1+t)*(1+e01)-1))

print("\n== [EDGE] equality / degenerate configurations ==")
z = prod_state([randvec(2), randvec(2)]); c = prod_state([randvec(2), randvec(2)])
for t in [0.3, 2/3, 1.0]:
    g = gaps(z, z, c, c, t, 2, 2); print("phi0=phi1, chi0=chi1 products, t=%.2f: P1 gap %+.2e (equality expected 0 when B'=1? B'=%.6f)" % (t, g['P1'], g['Bp']))
# zero energies: chi_k = phi_k (anchored both): e00 = e11 = 0
p0 = randvec(4); p1 = randvec(4)
for t in [2/3]:
    g = gaps(p0, p1, p0, p1, t, 2, 2); print("chi_k = phi_k (entangled, e00=e11=0): O1 gap %+.3e, Pk gap %+.3e, P1 gap %+.3e" % (g['O1'], g['Pk'], g['P1']))
# phases: multiply states by phases -> gaps invariant
q = [randvec(8) for _ in range(4)]; base = gaps(*q, 2/3, 3, 2)['O1']
ph = [np.exp(1j*rng.uniform(0, 6.3)) for _ in range(4)]
print("phase invariance of O1 gap: %.1e" % abs(gaps(*[p*v for p, v in zip(ph, q)], 2/3, 3, 2)['O1'] - base))
# local unitary invariance
from scipy.stats import unitary_group
Us = [unitary_group.rvs(2, random_state=1), unitary_group.rvs(2, random_state=2), unitary_group.rvs(2, random_state=3)]
UU = np.kron(np.kron(Us[0], Us[1]), Us[2])
print("LU invariance of O1 gap: %.1e" % abs(gaps(*[UU@v for v in q], 2/3, 3, 2)['O1'] - base))
