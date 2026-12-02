"""Numerical check of every step of PROOF.md (SL_t for all m, d, t <= 1/sqrt2).
Run from lemma/agentSLT/:  python3 -I chk_proof.py  > chk_proof.out
Tags [S1]..[S9], [LR*] refer to PROOF.md steps.
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, itertools
import slt

rng = np.random.default_rng(2026)
T0 = 1 / np.sqrt(2)

def rvec(D, sparse=False):
    z = rng.standard_normal(D) + 1j * rng.standard_normal(D)
    if sparse:
        z = z * (rng.random(D) < 0.3)
        if not np.any(z): z[0] = 1
    return z / np.linalg.norm(z)

def site_purities(v, m, d):
    X = v.reshape((d,) * m); out = []
    for j in range(m):
        M = np.moveaxis(X, j, 0).reshape(d, -1); rho = M @ M.conj().T; out.append(rho)
    return out

def pairs():
    """(name, phi, chi, m, d)"""
    P = []
    for (m, d, n) in [(1, 2, 20), (2, 2, 40), (3, 2, 40), (4, 2, 30), (5, 2, 15), (6, 2, 6), (8, 2, 3), (10, 2, 1), (2, 3, 25), (3, 3, 8), (2, 4, 8)]:
        for i in range(n):
            sp = (i % 3 == 2)
            P.append((f'rand m={m} d={d}', rvec(d ** m, sp), rvec(d ** m, sp), m, d))
        # near-product perturbations
        for i in range(n // 2 + 1):
            base = np.zeros(d ** m, complex); base[0] = 1
            eps = rng.uniform(0.01, 0.5)
            P.append((f'pert m={m} d={d}', base + eps * rvec(d ** m), base + eps * rvec(d ** m), m, d))
            P.append((f'prod-vs-pert m={m} d={d}', base, base + eps * rvec(d ** m), m, d))
    for m in range(1, 11):
        P.append((f'W_{m} vs 0', slt.zeros(m), slt.wst(m), m, 2))
        P.append((f'W_{m} vs W_{m}', slt.wst(m), slt.wst(m), m, 2))
        if m >= 2:
            P.append((f'GHZ+ vs GHZ- m={m}', slt.ghz(m), slt.ghz(m, -1), m, 2))
            P.append((f'0 vs GHZ m={m}', slt.zeros(m), slt.ghz(m), m, 2))
    for x in [0.01, 0.1, 0.5]:
        P.append((f'deformed F1 x={x}', slt.zeros(2), np.sqrt(1 - x) * slt.ket('00') + np.sqrt(x) * slt.ket('11'), 2, 2))
    Pp = (slt.ket('00') + slt.ket('11')) / np.sqrt(2); Pm = (slt.ket('00') - slt.ket('11')) / np.sqrt(2)
    P.append(('Phi+ vs Phi-', Pp, Pm, 2, 2))
    P.append(('Phi+Phi+ vs Phi-Phi-', np.kron(Pp, Pp), np.kron(Pm, Pm), 4, 2))
    return [(nm, a / np.linalg.norm(a), b / np.linalg.norm(b), m, d) for (nm, a, b, m, d) in P]

def lemmaR_LR(p, t):
    k = np.arange(len(p)); lam = 1 + 2 * t; kap = (1 - t) / t
    L = kap * (np.dot(p, lam ** k) - 1)
    mu = np.dot(p, k)
    R = 1 - max(p[0], np.sqrt(max(0.0, 1 - mu)))
    return L, R, mu

worst = {k: -np.inf for k in ['S1', 'S2', 'S3', 'S4', 'S5', 'S6', 'S7', 'S8', 'LR', 'LRchain', 'gap', 'gapST']}
tvals = [0.3, 0.5, 0.6, 2 / 3, 0.7, T0]
rows = []
for (name, phi, chi, m, d) in pairs():
    for t in tvals:
        Q = slt.evalpair(phi, chi, m, d, t)
        s0, s0p, q, e, B = Q['s'][0], Q['s2'][0], Q['q'], Q['e'], Q['B']
        pc = slt.popcount(m)
        X = np.zeros(m + 1)
        for T in range(1 << m): X[pc[T]] += q[T]
        rh = site_purities(phi, m, d); rhp = site_purities(chi, m, d)
        Pj = np.array([np.real(np.trace(r @ r)) for r in rh]); Ppj = np.array([np.real(np.trace(r @ r)) for r in rhp])
        cj = np.array([1 - np.real(np.trace(a @ b)) for a, b in zip(rh, rhp)])
        mu = np.dot(np.arange(m + 1), X)
        ov = abs(np.vdot(phi, chi)) ** 2
        # [S1] B >= sqrt(s0 s0')
        worst['S1'] = max(worst['S1'], np.sqrt(s0 * s0p) - B)
        # [S2] q_0 <= sqrt(s0 s0')
        worst['S2'] = max(worst['S2'], X[0] - np.sqrt(s0 * s0p))
        # [S3] s0 >= 1 - 1/4 sum(1-P_j)  (and for chi)
        worst['S3'] = max(worst['S3'], 1 - 0.25 * np.sum(1 - Pj) - s0, 1 - 0.25 * np.sum(1 - Ppj) - s0p)
        # [S4] c_j >= ((1-P_j)+(1-P'_j))/2
        worst['S4'] = max(worst['S4'], np.max(((1 - Pj) + (1 - Ppj)) / 2 - cj))
        # [S5] mu = E|T| = (1/2) sum c_j ;  [S6] P(odd) = (1-|<phi|chi>|^2)/2 <= 1/2
        worst['S5'] = max(worst['S5'], abs(mu - 0.5 * cj.sum()))
        worst['S6'] = max(worst['S6'], abs(X[1::2].sum() - (1 - ov) / 2), X[1::2].sum() - 0.5)
        # [S7] e = E (1+2t)^X - 1
        worst['S7'] = max(worst['S7'], abs(e - (np.dot(X, (1 + 2 * t) ** np.arange(m + 1)) - 1)))
        # [S8] sqrt(s0 s0') >= sqrt(1-mu) when mu <= 1
        if mu <= 1: worst['S8'] = max(worst['S8'], np.sqrt(1 - mu) - np.sqrt(s0 * s0p))
        if t <= T0 + 1e-12:
            L, R, _ = lemmaR_LR(X, t)
            worst['LR'] = max(worst['LR'], R - L)
            # chain: 1 - B <= 1 - sqrt(ss') <= R <= L = (1-t)e/t
            worst['LRchain'] = max(worst['LRchain'], (1 - np.sqrt(s0 * s0p)) - R)
            worst['gap'] = max(worst['gap'], Q['gap'])
            worst['gapST'] = max(worst['gapST'], 1 - np.sqrt(s0 * s0p) - (1 - t) / t * e)
        if name.startswith('W_') and 'vs 0' in name and abs(t - T0) < 1e-12:
            rows.append((name, Q['gap'], T0 - np.sqrt((m + 1) / (2 * m))))

print('Steps on spectator pairs (random m<=6,8,10 qubits, W_m and GHZ_m up to m=10, m<=3 qutrits, m=2 ququarts, perturbations of products, W, GHZ, Bell, deformed F1), t in', [round(x, 4) for x in tvals])
lab = {'S1': 'B_spec >= sqrt(s0 s0\')             max(sqrt(ss\')-B)',
       'S2': 'q_0 <= sqrt(s0 s0\')  (Thm B)         max(q0 - sqrt(ss\'))',
       'S3': 's0 >= 1 - sum(1-P_j)/4  (both)       max violation',
       'S4': 'c_j >= ((1-P_j)+(1-P\'_j))/2          max violation',
       'S5': 'E_q|T| = (1/2) sum_j c_j             max |diff|',
       'S6': 'P_q(|T| odd) = (1-|<phi|chi>|^2)/2 <= 1/2   max(|diff|, P_odd - 1/2)',
       'S7': 'e = E_q (1+2t)^|T| - 1                max |diff|',
       'S8': 'sqrt(s0 s0\') >= sqrt(1-mu) (mu<=1)   max violation',
       'LR': 'Lemma R: L >= R on the true q       max(R-L)   (t <= 1/sqrt2)',
       'LRchain': '1 - sqrt(s0 s0\') <= R              max violation (t <= 1/sqrt2)',
       'gap': 'SL_t gap = 1 - B - (1-t)e/t         max (must be <= 0, t <= 1/sqrt2)',
       'gapST': 'ST_t gap = 1 - sqrt(ss\') - (1-t)e/t max (must be <= 0, t <= 1/sqrt2)'}
for k in lab: print(f'  [{k}] {lab[k]}: {worst[k]:+.2e}')
print('  W_m vs |0^m> at t = 1/sqrt2: gap vs exact t - sqrt((m+1)/(2m)):')
for r in rows: print(f'     {r[0]:12s} gap {r[1]:+.6f}  exact {r[2]:+.6f}')

# ---------- Lemma R itself (pure probability), and its proof steps ----------
print('\n[LR-grid] Lemma R over distributions on {0..K} with P(odd) <= 1/2 (random + extreme points), t in (0, 1/sqrt2]:')
def h(k, t): return (1 - t) / t * ((1 + 2 * t) ** k - 1)
worstLR, worstLam, worstConv = -np.inf, -np.inf, -np.inf
for t in np.concatenate([np.linspace(0.05, T0, 60), [T0]]):
    for trial in range(400):
        K = rng.integers(1, 9)
        p = rng.dirichlet(np.ones(K + 1) * rng.choice([0.2, 1, 5]))
        odd = p[1::2].sum()
        if odd > 0.5:
            p[1::2] *= 0.5 / odd; p[0::2] *= 0.5 / p[0::2].sum()
        L, R, mu = lemmaR_LR(p, t)
        worstLR = max(worstLR, R - L)
        # Lambda reduction: L >= h1 s + D (mu - s)
        s = 1 - p[0]; h1, h2 = h(1, t), h(2, t); D = h2 - h1
        worstLam = max(worstLam, h1 * s + D * (mu - s) - L)
        worstConv = max(worstConv, max(h1 + D * (k - 1) - h(k, t) for k in range(1, 12)))
    # extreme family {0,1,2} with p1 = 1/2 (where the tight points live)
    for b in np.linspace(0, 0.5, 201):
        p = np.array([0.5 - b, 0.5, b]); L, R, _ = lemmaR_LR(p, t); worstLR = max(worstLR, R - L)
    for a in np.linspace(0, 0.5, 201):
        p = np.array([1 - a, a, 0.0]); L, R, _ = lemmaR_LR(p, t); worstLR = max(worstLR, R - L)
print(f'  max(R - L) = {worstLR:+.2e}  (<= 0);  [LR1] max(Lambda - L) = {worstLam:+.2e} (<= 0);  [LR0] max over k of (h1 + D(k-1) - h_k) = {worstConv:+.2e} (<= 0)')

# reduced 2-variable inequality: for (s, mu) with mu >= max(s, 2s-1/2): Lambda >= min(s, 1 - sqrt(1-mu)_+)
print('[LR2] reduced inequality Lambda(s,mu) >= min(s, 1-sqrt((1-mu)_+)) on a 400x400 grid of (s, mu), mu >= max(s, 2s-1/2):')
for t in [0.5, 0.6, 2 / 3, 0.7, T0, 0.71, 0.72]:
    h1, h2 = h(1, t), h(2, t); D = h2 - h1; w = np.inf; arg = None
    for s in np.linspace(0, 1, 401):
        lo = max(s, 2 * s - 0.5)
        for mu in np.linspace(lo, lo + 1.5, 401):
            Lam = h1 * s + D * (mu - s); R = min(s, 1 - np.sqrt(max(0, 1 - mu)))
            if Lam - R < w: w, arg = Lam - R, (s, mu)
    rho = (2 * t - 1) / (2 * (1 - t) * (1 + 2 * t)) if t > 0.5 else 0
    print(f'  t={t:.4f}: min(Lambda - min(R1,R2)) = {w:+.2e} at (s,mu)=({arg[0]:.3f},{arg[1]:.3f});  rho={rho:.4f} (<= 1-1/sqrt2 = {1-T0:.4f} iff t <= 1/sqrt2)')

# proof-specific endpoint checks
print('[LR3] endpoint inequalities for t in (1/2, 1/sqrt2]:')
w1 = w2 = w3 = -np.inf
for t in np.linspace(0.5001, T0, 300):
    h1, h2 = h(1, t), h(2, t); D = h2 - h1; rho = (1 - h1) / D
    sstar = 1 / (2 * (1 - rho))
    w1 = max(w1, (1 - 1 / np.sqrt(2)) - h1 / 2)              # h1/2 >= 1 - 1/sqrt2
    w2 = max(w2, sstar - (1 - rho), rho - (1 - T0))          # s* <= 1 - rho, rho <= 1 - 1/sqrt2
    w3 = max(w3, abs(rho - (2 * t - 1) / (2 * (1 - t) * (1 + 2 * t))))
print(f'  max((1-1/sqrt2) - h1/2) = {w1:+.2e} (<=0);  max(s* - (1-rho), rho - (1-1/sqrt2)) = {w2:+.2e} (<=0);  rho formula |diff| = {w3:.1e}')

# ---------- cross-check of slt.py against agentTWB/sl.py (independent implementation) ----------
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'agentTWB'))
try:
    import torch, sl as twb_sl
    dmax = 0.0
    for (m, d) in [(2, 2), (3, 2), (4, 2), (2, 3)]:
        for _ in range(4):
            phi, chi = rvec(d ** m), rvec(d ** m)
            for t in [0.5, 2 / 3, T0]:
                Q = slt.evalpair(phi, chi, m, d, t)
                e2, B2, _, _ = twb_sl.parts(torch.tensor(phi.reshape((d,) * m)), torch.tensor(chi.reshape((d,) * m)), m, t)
                dmax = max(dmax, abs(Q['e'] - e2.item()), abs(Q['B'] - B2.item()))
    print(f'[X] slt.py vs agentTWB/sl.py: max |diff| in (e, B_spec) = {dmax:.1e}')
except Exception as ex:
    print('[X] cross-check skipped:', ex)
