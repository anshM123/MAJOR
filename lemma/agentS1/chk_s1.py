"""Checks for PROOF.md (agentS1).  Run from lemma/agentS1/ as  python3 -I chk_s1.py  (output: chk_s1.out).
Theorem 2 (S1+, all m, d, t <= 1/sqrt2) and its proof steps:
 [P2]  4ab Pi_0(chi0 (x) chi1) = Pi_0(psi+ psi+) - Pi_0(psi- psi-),  psi_+- = a chi0 +- b chi1   (vector identity; and Pi_0 F = Pi_0)
 [P3]  4ab sqrt(nu_0) >= n+ sqrt(s+_0) - n- sqrt(s-_0)                                         (triangle inequality)
 [P4]  agentSLT ST_t on (phi, psi+^):  sqrt(s_0 s+_0) >= 1 - kappa e(phi, psi+^);   n+ e(phi,psi+^) = a^2 e0 + b^2 e1 + 2ab Re w
 [P4w] w = <phi chi0|A|phi chi1> = sum_T (lam^|T|-1) c_T equals the direct doubled-space value
 [P5]  |o| <= sqrt(s0 nu0) + kappa (a^2 e0 + b^2 e1 + 2ab Re w)/(4ab)   for every a, b > 0
 [P6]  (S1+)  |o| <= sqrt(s0 nu0) + (kappa/2)(sqrt(e0 e1) + Re w)       [optimal a/b]
 [S1]  (S1)   |o| <= B_nu + kappa sqrt(e0 e1)
 [SH]  sharpness: t > 1/sqrt2, phi = |0^m>, chi0 = chi1 = W_m: S1 gap = t - sqrt((m+1)/(2m)) > 0 for m > 1/(2t^2-1)
 [CX]  the saved (S30) counterexample of agentOVR (m = 4): S30 gap > 0 but S1, S1+ hold
 [AH]  half-spectator frames: AH_tw excess (agentOVR/agentTWB code) <= 0 and O1-gap <= t * S1-gap
 [REF] refuted intermediate statements (see RESULTS.md): (S1R) linearized S1, (G) linear-gain, (Kb).
"""
import sys, os
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import s1lib as L

rng = np.random.default_rng(2026)
TS = [0.3, 0.5, 2 / 3, 0.7, 1 / np.sqrt(2)]

def families(m, d):
    Z = L.zeros(m, d); W = L.wst(m, d); G = L.ghz(m, d); Gm = L.ghz(m, d, -1)
    out = [('0WW', Z, W, W), ('0W0', Z, W, Z), ('00W', Z, Z, W), ('0GG-', Z, G, Gm), ('0GW', Z, G, W), ('WW0', W, W, Z),
           ('GGG-', G, G, Gm), ('W0W', W, Z, W)]
    if m >= 2:
        D = L.dicke(m, 2, d); B0, B1, B2 = L.bellprod(m, d, 0), L.bellprod(m, d, 1), L.bellprod(m, d, 2)
        out += [('0DD', Z, D, D), ('0WD', Z, W, D), ('D0D', D, Z, D), ('0B0B1', Z, B0, B1), ('B00', B0, Z, Z),
                ('B0B', B0, Z, B0), ('BBB2', B0, B0, B2), ('B2B1B1', B2, B1, B1), ('0WB', Z, W, B1)]
    for k in range(8):   # random: phi = |0>, product, entangled; chi near phi / random / chi1 near chi0
        ph = [Z, L.randprod(m, d, rng), L.randstate(m, d, rng)][k % 3]
        eps = [0.05, 0.3, 1.0, 5.0][k % 4]
        c0 = ph + eps * L.randstate(m, d, rng); c0 /= np.linalg.norm(c0)
        c1 = (ph + eps * L.randstate(m, d, rng)) if k % 2 else (c0 + 0.2 * L.randstate(m, d, rng))
        c1 /= np.linalg.norm(c1)
        out.append(('rand%d' % k, ph, c0, c1))
    # GHZ-type small-amplitude (the (G) counterexample family) and GHZ+- with o != 0
    th = 0.3; gh = np.cos(th) * Z + np.sin(th) * L.ket([1] * m, d)
    gh2 = np.cos(th) * Z - np.sin(th) * L.ket([1] * m, d)
    out += [('0gg', Z, gh, gh), ('0gg-', Z, gh, gh2)]
    return out

worst = dict(P2=0., P2F=0., P3=np.inf, P4=np.inf, P4id=0., P4w=0., P5=np.inf, P6=np.inf, S1=np.inf, S1e=np.inf)
count = 0
for m, d in [(2, 2), (3, 2), (4, 2), (5, 2), (6, 2), (7, 2), (2, 3), (3, 3)]:
    for nm, ph, c0, c1 in families(m, d):
        for t in TS:
            kap = (1 - t) / t; lam = 1 + 2 * t
            Q = L.ev(ph, c0, c1, m, d, t)
            o = Q['o']; ph_ = np.exp(-1j * np.angle(o)) if abs(o) > 0 else 1.0
            c1r = c1 * ph_                                     # phase: <chi0|chi1r> = |o|
            Qr = L.ev(ph, c0, c1r, m, d, t)
            e0, e1 = Qr['e0'], Qr['e1']; s0 = Qr['s'][0].real; nu0 = Qr['nu'][0].real; ao = abs(Qr['o'])
            hT = np.array([lam ** k - 1 for k in Qr['pc']])
            w = np.sum(hT * Qr['c'])                           # <phi chi0|A|phi chi1r>
            if m <= 4 and d ** (2 * m) <= 6561 and t == TS[2]:
                X = L.doubled(ph, c1r, m, d); Y = L.doubled(ph, c0, m, d)
                wd = np.vdot(Y, L.G_op(X, m, t)) - np.vdot(Y, X)
                worst['P4w'] = max(worst['P4w'], abs(wd - w))
            ratios = [0.25, 0.5, 1.0, 2.0, 4.0]
            if e0 > 1e-14 and e1 > 1e-14:
                ratios.append(np.sqrt(np.sqrt(e1 / e0)))        # optimal a/b = (e1/e0)^(1/2)... a^2 e0 = b^2 e1
            for rat in ratios:
                a, b = rat / np.sqrt(1 + rat ** 2), 1 / np.sqrt(1 + rat ** 2)
                pp, pm = a * c0 + b * c1r, a * c0 - b * c1r
                npl, nmi = np.linalg.norm(pp) ** 2, np.linalg.norm(pm) ** 2
                if m <= 4 and t == TS[2]:
                    lhs = 4 * a * b * L.Pi_empty(L.doubled(c0, c1r, m, d), m)
                    rhs = L.Pi_empty(L.doubled(pp, pp, m, d), m) - L.Pi_empty(L.doubled(pm, pm, m, d), m)
                    worst['P2'] = max(worst['P2'], np.abs(lhs - rhs).max())
                    T10 = L.doubled(c1r, c0, m, d); T01 = L.doubled(c0, c1r, m, d)
                    worst['P2F'] = max(worst['P2F'], np.abs(L.Pi_empty(T10, m) - L.Pi_empty(T01, m)).max())
                spl = L.self_s0(pp, m, d); smi = L.self_s0(pm, m, d) if nmi > 1e-14 else 0.0
                worst['P3'] = min(worst['P3'], 4 * a * b * np.sqrt(nu0) - (npl * np.sqrt(spl) - nmi * np.sqrt(smi)))
                ep = L.energy(ph, pp, m, d, t)
                worst['P4'] = min(worst['P4'], np.sqrt(s0 * spl) - (1 - kap * ep))
                worst['P4id'] = max(worst['P4id'], abs(npl * ep - (a * a * e0 + b * b * e1 + 2 * a * b * w.real)))
                worst['P5'] = min(worst['P5'], np.sqrt(s0 * nu0) + kap * (a * a * e0 + b * b * e1 + 2 * a * b * w.real) / (4 * a * b) - ao)
            worst['P6'] = min(worst['P6'], np.sqrt(s0 * nu0) + kap / 2 * (np.sqrt(max(e0 * e1, 0)) + w.real) - ao)
            worst['S1'] = min(worst['S1'], -Q['gap'])
            worst['S1e'] = min(worst['S1e'], np.sqrt(s0 * nu0) + kap * np.sqrt(max(e0 * e1, 0)) - ao)
            count += 1
print(f'checked {count} triples (phi, chi0, chi1): m = 2..7 (d=2), m = 2,3 (d=3); t in {[round(x, 4) for x in TS]}')
print(f'[P2]  max |4ab Pi0(chi0 chi1) - Pi0(psi+psi+) + Pi0(psi-psi-)| (m<=4)       = {worst["P2"]:.1e}')
print(f'[P2]  max |Pi0(chi1 chi0) - Pi0(chi0 chi1)|  (Pi0 F = Pi0)                     = {worst["P2F"]:.1e}')
print(f'[P3]  min (4ab sqrt(nu0) - n+ sqrt(s+0) + n- sqrt(s-0))                        = {worst["P3"]:+.2e}  (>= 0)')
print(f'[P4]  min (sqrt(s0 s+0) - 1 + kappa e(phi,psi+))   [agentSLT ST_t]            = {worst["P4"]:+.2e}  (>= 0)')
print(f'[P4]  max |n+ e(phi,psi+) - (a^2 e0 + b^2 e1 + 2ab Re w)|                     = {worst["P4id"]:.1e}')
print(f'[P4w] max |w(pattern sum) - w(direct doubled-space G)|  (m<=4)                = {worst["P4w"]:.1e}')
print(f'[P5]  min over a/b of slack in |o| <= sqrt(s0 nu0) + kappa(..)/(4ab)            = {worst["P5"]:+.2e}  (>= 0)')
print(f'[P6]  min slack of (S1+) |o| <= sqrt(s0 nu0) + kappa/2 (sqrt(e0 e1) + Re w)    = {worst["P6"]:+.2e}  (>= 0)')
print(f'[S1e] min slack of |o| <= sqrt(s0 nu0) + kappa sqrt(e0 e1)                     = {worst["S1e"]:+.2e}  (>= 0)')
print(f'[S1]  min slack of (S1) |o| <= B_nu + kappa sqrt(e0 e1)                        = {worst["S1"]:+.2e}  (>= 0)')

# [SH] sharpness for t > 1/sqrt2
for t in [0.72, 0.75]:
    for m in [4, 6, 8, 10]:
        Q = L.ev(L.zeros(m), L.wst(m), L.wst(m), m, 2, t)
        print(f'[SH]  t={t} m={m:2d} phi=|0>, chi0=chi1=W: S1 gap {Q["gap"]:+.6f}  predicted t - sqrt((m+1)/(2m)) = {t - np.sqrt((m + 1) / (2 * m)):+.6f}')

# [CX] agentOVR's (S30) counterexample
x = np.load(os.path.join(HERE, '..', 'agentOVR', 'cx_S30_m4.npy')); z = (x[:64] + 1j * x[64:]).reshape(4, 16)
c0, c1 = z[2] / np.linalg.norm(z[2]), z[3] / np.linalg.norm(z[3]); t = 2 / 3; kap = (1 - t) / t
Q = L.ev(L.zeros(4), c0, c1, 4, 2, t)
s30 = abs(Q['o']) - np.sqrt(Q['nu'][0].real) - np.sqrt((1 - np.sqrt(Q['sc0'][0].real)) * (1 - np.sqrt(Q['sc1'][0].real)))
hT = np.array([(1 + 2 * t) ** k - 1 for k in Q['pc']]); o = Q['o']; w = np.sum(hT * Q['c']) * np.exp(-1j * np.angle(o))
s1p = abs(o) - np.sqrt(Q['nu'][0].real) - kap / 2 * (np.sqrt(Q['e0'] * Q['e1']) + w.real)
print(f'[CX]  cx_S30_m4 (phi=|0000>): S30 gap {s30:+.4f} (>0: refuted); S1 gap {Q["gap"]:+.4f}; S1+ gap {s1p:+.4f} (<0: hold)')

# [AH] half-spectator frames through agentOVR / agentTWB code
try:
    sys.path.insert(0, os.path.join(HERE, '..', 'agentOVR'))
    import ovr  # noqa
    wAH, wO = -np.inf, -np.inf
    for m, d in [(2, 2), (3, 2), (4, 2), (2, 3)]:
        n = m + 1; e = np.eye(d)
        for k in range(8):
            ph = L.zeros(m, d) if k % 2 else L.randstate(m, d, rng)
            eps = [0.1, 0.5, 2.0, 5.0][k % 4]
            c0 = ph + eps * L.randstate(m, d, rng); c1 = ph + eps * L.randstate(m, d, rng)
            c0 /= np.linalg.norm(c0); c1 /= np.linalg.norm(c1)
            for t in [0.5, 2 / 3, 1 / np.sqrt(2)]:
                fr = (np.kron(e[0], ph), np.kron(e[1], ph), np.kron(e[0], c0), np.kron(e[1], c1))
                Qf, sU, sV = ovr.law_np(*fr, n, d); A = ovr.Aop(Qf, n, t)
                exc = -ovr.gval(A) / (2 * t) - ovr.Bt(sU, sV, n, t)
                wAH = max(wAH, exc)
                Q = L.ev(ph, c0, c1, m, d, t)
                # O1 gap on the half-spectator frame: t|<phi chi1|G|phi chi0>| - t B_nu - sqrt(e0 e1)
                hT = np.array([(1 + 2 * t) ** kk for kk in Q['pc']])
                Z = np.sum(hT * Q['c'])
                o1 = t * abs(Z) - t * Q['Bnu'] - np.sqrt(Q['e0'] * Q['e1'])
                wO = max(wO, o1 - t * Q['gap'])
    print(f'[AH]  half-spectator frames (n = 3,4,5 at d=2; n = 3 at d=3; t = 1/2, 2/3, 1/sqrt2): max AH_tw excess = {wAH:+.2e} (<= 0)')
    print(f'[AH]  max (O1 gap - t * S1 gap) = {wO:+.2e} (<= 0: S1 => O1 => AH, agentOVR Prop 5.3)')
except Exception as ex:
    print('[AH] skipped:', repr(ex))

# [REF] refuted intermediate statements
t = 2 / 3; kap = (1 - t) / t; m = 3
dl = 1e-3; al, be = np.sqrt(0.5 + dl), np.sqrt(0.5 - dl)
c0 = al * L.zeros(m) + be * L.ket([1] * m); c1 = al * L.zeros(m) - be * L.ket([1] * m)
Q = L.ev(L.zeros(m), c0, c1, m, 2, t); hT = np.array([kap * ((1 + 2 * t) ** k - 1) for k in Q['pc']]); o = Q['o']
s1r = (np.conj(o) * np.sum((1 - hT) * Q['c'])).real / abs(o) - Q['Bnu']
print(f'[REF] (S1R) Re(conj(o) sum_T (1-h_T) c_T)/|o| <= B_nu at phi=|000>, chi0/1 = sqrt(1/2+-..)|000> +- ..|111>: gap {s1r:+.4f} (>0: REFUTED); S1 gap {Q["gap"]:+.3f}')
for th in [0.2, 0.1, 0.05]:
    m = 4; ch = np.cos(th) * L.zeros(m) + np.sin(th) * L.ket([1] * m)
    Q = L.ev(L.zeros(m), ch, ch, m, 2, t); gam = 2 * t - 1
    g = abs(Q['c'][0] + gam * sum(Q['c'][1 << j] for j in range(m))) - np.sqrt(Q['s'][0] * Q['nu'][0].real)
    print(f'[REF] (G) |c_0 + (2t-1) sum_|T|=1 c_T| <= sqrt(s0 nu0) at phi=|0000>, chi0=chi1=cos({th})|0000>+sin({th})|1111>: gap {g:+.2e} (>0: REFUTED)')
x = np.load(os.path.join(HERE, 'cx_Kb_free_m4_d2.npy')); D = 16; z = (x[:3 * D] + 1j * x[3 * D:]).reshape(3, D)
vs = [v / np.linalg.norm(v) for v in z]; Q = L.ev(*vs, 4, 2, t)
muc = np.sum(Q['pc'] * Q['c'])
kb = abs(Q['o']) ** 2 * (1 - abs(muc)) - Q['s'][0] * Q['nu'][0].real
print(f'[REF] (Kb) s0 nu0 >= |o|^2 (1 - |<phi chi0|N|phi chi1>|) at cx_Kb_free_m4_d2.npy: gap {kb:+.4f} (>0: REFUTED)')
