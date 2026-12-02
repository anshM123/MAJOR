"""agentO1: checks for Lemma C (empty-pattern cross bounds) and Proposition S (complementary-pair overlap bound).
Run: python3 -I chk_s4.py
 [C]  |<A0|Pi_0|A1>| <= sqrt(piU_0 piV_0) and |<p|Pi_0|q>| <= sqrt(piU_0 piV_0)   (A_k = phi_k chi_k, p = phi0 chi1, q = phi1 chi0)
 [S1] identity 4ab(o - Re c0) = ||(1-Pi_0)Psi+||^2 - ||(1-Pi_0)Psi-||^2,  Psi_+- = a A0 +- b A1   (o, c0 phase-aligned)
 [S2] ||(1-Pi_0)Psi||^2 <= <Psi|Ahat|Psi>/(2t) for the (entangled) Psi_+
 [S]  |o| <= |c0| + (sqrt(e00 e11) + Re w^)/(4t) <= sqrt(piU_0 piV_0) + sqrt(e00 e11)/(2t)   (min slack)
 [Sk] for t <= 1/2:  |o| <= sqrt(piU_0 piV_0) + kappa sqrt(e00 e11)
 [REF] exact refutations: AQ1 at m=1 (phi0=chi0=|0>, phi1=chi1=|1>), P1 at the Bell one-site quadruple (m=2)
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import o1lib as L

rng = np.random.default_rng(5)
def unit(v): return v / np.linalg.norm(v)
def rvec(n): return unit(rng.standard_normal(n) + 1j * rng.standard_normal(n))

def quad(m, d, kind):
    D = d ** m
    if kind == 'rand': return [rvec(D) for _ in range(4)]
    if kind == 'near':
        z = L.zeros(m, d).reshape(-1); return [unit(z + 0.2 * rvec(D)) for _ in range(4)]
    S = L.structured(m, d); keys = list(S)
    return [unit(S[keys[rng.integers(len(keys))]].reshape(-1) + 0.05 * rvec(D)) for _ in range(4)]

wC = -1e9; wS1 = 0; wS2 = -1e9; wS = -1e9; wSk = -1e9; n = 0
for t in [0.2, 0.35, 0.5, 2 / 3, 1 / np.sqrt(2), 0.9]:
    for m, d in [(1, 2), (2, 2), (3, 2), (4, 2), (2, 3)]:
        for kind in ['rand', 'near', 'struct']:
            for _ in range(5):
                ph = quad(m, d, kind)
                b = L.brute(*[v.reshape((d,) * m) for v in ph], m, d, t)
                q = L.quantities(*[v.reshape((d,) * m) for v in ph], m, d, t)
                A0 = np.kron(ph[0], ph[2]); A1 = np.kron(ph[1], ph[3])
                p = np.kron(ph[0], ph[3]); qv = np.kron(ph[1], ph[2])
                P0 = b['Pi'](0); Ah = b['G'] - np.eye(len(A0))
                B0 = np.sqrt(max(q['piU'][0] * q['piV'][0], 0))
                c0 = np.vdot(A0, P0 @ A1); cpq = np.vdot(p, P0 @ qv)
                wC = max(wC, abs(c0) - B0, abs(cpq) - B0)
                o = np.vdot(A0, A1); ph_ = np.exp(-1j * np.angle(o)) if abs(o) > 1e-14 else 1.0
                A1p = ph_ * A1                       # phase-align: <A0|A1p> = |o|
                ca = np.vdot(A0, P0 @ A1p); w = np.vdot(A0, Ah @ A1p)
                e00, e11 = q['e00'], q['e11']
                if e00 > 1e-12 and e11 > 1e-12:
                    a_, b_ = (e11 / e00) ** 0.25, 1.0
                else:
                    a_, b_ = 1.0, 1.0
                for (aa, bb) in [(a_, b_), (1.0, 1.0), (0.3, 1.0)]:
                    Pp = aa * A0 + bb * A1p; Pm = aa * A0 - bb * A1p
                    lhs = 4 * aa * bb * (abs(o) - ca.real)
                    rhs = np.linalg.norm(Pp - P0 @ Pp) ** 2 - np.linalg.norm(Pm - P0 @ Pm) ** 2
                    wS1 = max(wS1, abs(lhs - rhs))
                    wS2 = max(wS2, np.linalg.norm(Pp - P0 @ Pp) ** 2 - np.real(np.vdot(Pp, Ah @ Pp)) / (2 * t))
                ee = np.sqrt(max(e00 * e11, 0))
                wS = max(wS, abs(o) - abs(ca) - (ee + w.real) / (4 * t), abs(o) - B0 - ee / (2 * t))
                if t <= 0.5: wSk = max(wSk, abs(o) - B0 - (1 - t) / t * ee)
                n += 1
print(f'[C]  max (|c0| - sqrt(piU0 piV0), |<p|Pi0|q>| - sqrt(piU0 piV0)) = {wC:+.2e} (<= 0)   ({n} quadruples)')
print(f'[S1] max |identity error| = {wS1:.1e}')
print(f'[S2] max (||(1-Pi0)Psi+||^2 - <Psi+|Ahat|Psi+>/(2t)) = {wS2:+.2e} (<= 0)')
print(f'[S]  max slack violation of Proposition S (both forms) = {wS:+.2e} (<= 0)')
print(f'[Sk] t <= 1/2: max (|o| - sqrt(piU0 piV0) - kappa sqrt(e00 e11)) = {wSk:+.2e} (<= 0)')

# exact refutations
t = 2 / 3
z0 = np.array([1, 0], complex); z1 = np.array([0, 1], complex)
q = L.extras(L.quantities(z0, z1, z0, z1, 1, 2, t), 1, t)
aq1 = abs(q['Ahx']) - (q['B'] - np.sqrt(q['piU'][0] * q['piV'][0])) - np.sqrt(max(q['e00'] * q['e11'], 0))
print(f'[REF] AQ1 at m=1, phi0=chi0=|0>, phi1=chi1=|1>, t=2/3: gap = {aq1:+.6f} (exact t - 1/2 = {t - 0.5:+.6f}); O1 gap there = {float(q["gap"]):+.4f}')
bell = (np.array([1, 0, 0, 1], complex) / np.sqrt(2)).reshape(2, 2)
q = L.quantities(bell, bell, bell, bell, 2, 2, t)
beta = 2 * t - 1
Bp = np.sum(np.array([beta ** k for k in q['pc']]) * np.sqrt(np.clip(q['piU'] * q['piV'], 0, None)))
p1 = abs(q['Z']) - Bp - np.sqrt(q['e00'] * q['e11'])
print(f'[REF] P1 at phi0=phi1=chi0=chi1=Bell (m=2), t=2/3: gap = {p1:+.6f} (exact (1-beta^2)/4 = {(1 - beta ** 2) / 4:+.6f}); O1 gap there = {float(q["gap"]):+.4f}')
