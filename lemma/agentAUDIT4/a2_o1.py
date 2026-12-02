"""Audit of agentO1: Lemma W, Prop 1, Thm T, Thm P, Prop A, Cor T, Lemma C, Prop S; agentOVR Prop 5 reduction."""
import numpy as np, itertools, sys
import os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from a4lib import *
rng = np.random.default_rng(2024)
TS = [0.05, 0.3, 0.5, 2/3, 1/np.sqrt(2), 0.9, 1.0]
def wedge(x, y): return np.sqrt(max(0, np.vdot(x,x).real*np.vdot(y,y).real - abs(np.vdot(x,y))**2))

print("== sanity: my library reproduces known refutations ==")
bell = nrm(np.array([1,0,0,1.]))+0j
g = gaps(bell, bell, bell, bell, 2/3, 2, 2); print("(P1) at Bell^4, m=2, t=2/3: gap %.6f (claimed 2/9=%.6f)" % (g['P1'], 2/9))
z = np.array([1,0,0,0.])+0j
g = gaps(z, z, bell, bell, 1.0, 2, 2); print("(O1) at (|00>,|00>,Phi+,Phi+), t=1: gap %.6f (claimed 1-sqrt(3)/2=%.6f)" % (g['O1'], 1-np.sqrt(3)/2))
g = gaps(np.array([1,0.])+0j, np.array([0,1.])+0j, np.array([1,0.])+0j, np.array([0,1.])+0j, 2/3, 1, 2)
print("m=1 anchored GHZ: |Z|=%.6f B'=%.6f (tight, both t)" % (abs(g['Z']), g['Bp']))

print("\n== [W] Lemma W (wedge Ptolemy), random + adversarial ==")
def Wgap(x, d):
    a, b, c, f = vecs_from(x, [d]*4)
    lhs = abs(np.vdot(a,b)*np.vdot(f,c) - np.vdot(a,c)*np.vdot(f,b))
    return lhs - wedge(a,b)*wedge(c,f) - wedge(a,c)*wedge(b,f)
for d in [2, 3, 5]:
    rnd = max(Wgap(rng.normal(size=8*d), d) for _ in range(3000))
    b, _ = adv(lambda x: Wgap(x, d), 8*d, starts=20)
    print("d=%d random max %.2e, adversarial max %.2e" % (d, rnd, b))
# edge: b = c, b ⟂ c, a = b, f = c
a = randvec(3); b = randvec(3); print("edge b=c: gap %.1e" % Wgap(np.concatenate([np.r_[v.real, v.imag] for v in [a,b,b,randvec(3)]]), 3))

print("\n== [P1-m1] Prop 1: every m=1 quadruple satisfies (P1), all t in (0,1] ==")
for d in [2, 3]:
    for t in TS:
        b, _ = adv(lambda x: gaps(*vecs_from(x, [d]*4), t, 1, d)['P1'], 8*d, starts=10)
        print("d=%d t=%.3f max (P1) gap %.2e" % (d, t, b))

print("\n== [wl] weight lemma w_{k1} beta^{k2} <= w_{k1+k2}, exhaustive grid ==")
worst = -9
for t in np.linspace(0.001, 1, 400):
    bb = beta(t)
    for k1 in range(14):
        for k2 in range(14):
            worst = max(worst, wE(k1,t)*(bb**k2 if k2 else 1) - wE(k1+k2, t))
print("max violation %.2e" % worst)

print("\n== [TP] Theorem P (all-product quadruples): adversarial (P1) ==")
def prodquad(x, m, d):
    vs = vecs_from(x, [d]*(4*m))
    return [prod_state(vs[k*m:(k+1)*m]) for k in range(4)]
for (m, d) in [(2,2), (3,2), (2,3)]:
    for t in [0.3, 0.5, 2/3, 1/np.sqrt(2), 1.0]:
        b, _ = adv(lambda x: gaps(*prodquad(x, m, d), t, m, d)['P1'], 8*d*m, starts=6)
        print("m=%d d=%d t=%.3f max (P1) gap %.2e" % (m, d, t, b))

print("\n== [PA] Prop A (phi0=chi0=z product; phi1, chi1 entangled): adversarial (P1) ==")
for (m, d) in [(2,2), (3,2), (2,3)]:
    for t in [0.3, 0.5, 2/3, 1.0]:
        def f(x):
            vs = vecs_from(x, [d]*m + [d**m]*2); zz = prod_state(vs[:m])
            return gaps(zz, vs[m], zz, vs[m+1], t, m, d)['P1']
        b, _ = adv(f, 2*d*m + 4*d**m, starts=6)
        print("m=%d d=%d t=%.3f max (P1) gap %.2e" % (m, d, t, b))
# relabelled version phi1 = chi1 = product
for t in [0.5, 2/3]:
    def f(x):
        vs = vecs_from(x, [2,2,4,4]); zz = prod_state(vs[:2])
        return gaps(vs[2], zz, vs[3], zz, t, 2, 2)['P1']
    b, _ = adv(f, 24, starts=6); print("relabelled phi1=chi1=z, m=2 d=2 t=%.3f max gap %.2e" % (t, b))

print("\n== [TT] Theorem T / Cor T: (O1)x(P1) and (P1)x(P1) on product cuts with entangled factors ==")
def tens(q1, q2): return [np.kron(a, b) for a, b in zip(q1, q2)]
for t in [0.5, 2/3, 1/np.sqrt(2)]:
    # Q1 half-spectator on 2 qubits (phi0=phi1 entangled), Q2 one-site qubit: (O1)
    def f(x):
        vs = vecs_from(x, [4,4,4] + [2]*4)
        q1 = [vs[0], vs[0], vs[1], vs[2]]; q2 = vs[3:7]
        return gaps(*tens(q1, q2), t, 3, 2)['O1']
    b, _ = adv(f, 2*12+16, starts=6); print("t=%.3f half-spectator(m=2) x one-site: max (O1) gap %.2e" % (t, b))
    # Q1 anchored entangled on 2 qubits, Q2 one-site: (P1)
    def f(x):
        vs = vecs_from(x, [2,2,4,4] + [2]*4); zz = prod_state(vs[:2])
        q1 = [zz, vs[2], zz, vs[3]]; q2 = vs[4:8]
        return gaps(*tens(q1, q2), t, 3, 2)['P1']
    b, _ = adv(f, 8+16+16, starts=6); print("t=%.3f anchored(m=2) x one-site: max (P1) gap %.2e" % (t, b))

print("\n== [C],[S] Lemma C and Proposition S ==")
for (m, d) in [(2,2), (3,2), (2,3)]:
    n = d**m
    def fC(x, which):
        p0, p1, c0, c1 = vecs_from(x, [n]*4)
        A0 = pair(p0, c0, m, d); A1 = pair(p1, c1, m, d); p = pair(p0, c1, m, d); q = pair(p1, c0, m, d)
        piU = law(p0, p1, m, d); piV = law(c0, c1, m, d); e = frozenset()
        rhs = np.sqrt(piU[e]*piV[e])
        if which == 0: return abs(ip(A0, PiE(A1, e, m))) - rhs
        if which == 1: return abs(ip(p, PiE(q, e, m))) - rhs
        o = abs(np.vdot(p0, p1)*np.vdot(c0, c1))
        for t in [0.3, 0.5, 2/3, 1.0]:
            pass
        return o, rhs, energy(p0, c0, 2/3, m, d), energy(p1, c1, 2/3, m, d)
    b0, _ = adv(lambda x: fC(x, 0), 8*n, starts=6); b1, _ = adv(lambda x: fC(x, 1), 8*n, starts=6)
    print("m=%d d=%d Lemma C: max |<A0|Pi0|A1>| - sqrt(piU0 piV0) = %.2e ; |<p|Pi0|q>| version %.2e" % (m, d, b0, b1))
    for t in [0.3, 0.5, 2/3, 1.0]:
        def fS(x):
            p0, p1, c0, c1 = vecs_from(x, [n]*4)
            piU = law(p0, p1, m, d); piV = law(c0, c1, m, d); e = frozenset()
            o = abs(np.vdot(p0, p1)*np.vdot(c0, c1))
            return o - np.sqrt(piU[e]*piV[e]) - np.sqrt(max(0,energy(p0,c0,t,m,d))*max(0,energy(p1,c1,t,m,d)))/(2*t)
        b, _ = adv(fS, 8*n, starts=5)
        print("   Prop S t=%.2f max gap %.2e" % (t, b))

print("\n== [P5] agentOVR Prop 5: AH_tw on u_k=|k>phi_k, v_k=|k>chi_k  <=>  (O1); g by direct inf over det M = 1 ==")
def frameA(phi0, phi1, chi0, chi1, t, m, d):
    n = m+1
    e0 = np.zeros(d); e0[0] = 1; e1 = np.zeros(d); e1[1] = 1
    U = [np.kron(e0, phi0), np.kron(e1, phi1)]; V = [np.kron(e0, chi0), np.kron(e1, chi1)]
    A = np.zeros((4,4), complex)
    for i, (k, l) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
        for j, (k2, l2) in enumerate([(0,0),(0,1),(1,0),(1,1)]):
            T1 = pair(U[k], V[l], n, d); T2 = pair(U[k2], V[l2], n, d)
            A[i, j] = ip(T1, Gop(T2, t, n)) - ip(T1, T2)
    # B_t from frame: sigma_K = 2<u0u1|Pi_K|u0u1>, K odd, weight t^{|K|-1}
    TU = pair(U[0], U[1], n, d); TV = pair(V[0], V[1], n, d); B = 0
    for K in subsets(n):
        if len(K) % 2 == 1:
            sU = 2*ip(TU, PiE(TU, K, n)).real; sV = 2*ip(TV, PiE(TV, K, n)).real
            B += t**(len(K)-1)*np.sqrt(max(sU,0)*max(sV,0))
    return A, B
def g_direct(A):
    """inf over |det M|=1 of <vec M|A^Gamma|vec M>; A^Gamma_{(kl),(k'l')} = A_{(kl'),(k'l)}"""
    AG = np.zeros((4,4), complex)
    for k,l,k2,l2 in itertools.product(range(2), repeat=4):
        AG[2*k+l, 2*k2+l2] = A[2*k+l2, 2*k2+l]
    def f(x):
        Mv = x[:4]+1j*x[4:]; det = Mv[0]*Mv[3]-Mv[1]*Mv[2]
        Mv = Mv/np.sqrt(det+0j)  # det -> 1
        return np.vdot(Mv, AG@Mv).real
    best = np.inf
    for s in range(40):
        r = minimize(f, rng.normal(size=8), method='Nelder-Mead', options=dict(maxiter=4000, xatol=1e-12, fatol=1e-14))
        r = minimize(f, r.x, method='BFGS'); best = min(best, r.fun)
    return best
from scipy.optimize import minimize
mx = 0
for trial in range(24):
    m, d = [(1,2),(2,2),(1,3),(2,3)][trial % 4]; t = [2/3, 1/np.sqrt(2), 0.4, 1.0][trial % 4]
    vs = [randvec(d**m) for _ in range(4)]
    if trial % 6 == 5: vs[2] = vs[0]  # anchored-ish
    A, Bf = frameA(*vs, t, m, d); gq = gaps(*vs, t, m, d)
    gA = g_direct(A)
    ah_exc = -gA/(2*t) - Bf     # AH_tw excess (>0 = violation)
    mx = max(mx, abs(ah_exc - gq['O1']/t), abs(Bf - gq['B']), abs(A[1,2] + t*gq['Z']))
    if trial < 4: print("  m=%d d=%d t=%.3f: AH excess %.6f, O1gap/t %.6f; diag A_{01,01}=%.4f vs e01=%.4f" % (m, d, t, ah_exc, gq['O1']/t, A[1,1].real, energy(vs[0], vs[3], t, m, d)))
print("max |AH_tw excess - O1gap/t|, |B_frame - B_t|, |A_{01,10} + tZ| over 24 frames: %.1e" % mx)
