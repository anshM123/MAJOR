"""agentO1B chk_M: step-by-step check of Theorem M (orthogonal-flip lifting) in PROOF.md.

Quadruple on [m] = K u R (K first):  phi_k = z_k (x) phi'_k,  z_0 = (x)_{j in K} a_j,  z_1 = (x)_{j in K} b_j,  a_j _|_ b_j,
base pair (phi'_0, phi'_1) on R:  'eq'  phi'_0 = phi'_1 (random, entangled)   [base = agentS1 Thm 2, t <= 1/sqrt2]
                                  'one' |R| = 1, phi'_0, phi'_1 arbitrary      [base = agentO1 Prop 1, all t in (0,1]]
                                  'none' R empty                              [trivial base]
chi_0, chi_1 arbitrary on [m].
Tags:
 [MZ]  Z = (-t)^|K| <xi1|M'|xi0>                               (identity)
 [ME0],[ME1] energy lower bounds (Step 2)
 [MB1] B' >= sum_E'' beta^|E''| sqrt(pi'U_E'') ||Pi_E'' W||,  W = sum_x omega_x chi0(x) (x) chi1(xbar)   (Step 3)
 [MB2] ... >= omega_0 B'_R[xi0 xi1] - sum_{x!=0} omega_x |chi0(x)||chi1(xbar)|
 [MU]  base inequality |<xi1|M'|xi0>| <= B'_R[xi0 xi1] + sqrt(E'0 E'1)/t   (coefficient 1 for 'one'/'none')
 [MZc] |Z| <= t^|K| (B'_R[xi0 xi1] + sqrt(E'0 E'1)/t);  [MC1] <= B' + rest + t^(|K|-1) sqrt(E'0(xi0)E'1(xi1))
 [MC2] ... <= B' + sqrt(sum_x A_x * sum_x C_x)/t   (Cauchy-Schwarz; with [ME0],[ME1] this is <= B' + sqrt(e00 e11)/t)
 [PK]  (Pk) slack;  [P1] (P1) slack for 'one'/'none' (t >= 1/2);  [O1] (O1) slack
All printed numbers are max over instances of (lhs - rhs) (<= 0 up to round-off means the step holds).
"""
import sys, os, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import o1lib as L
import hl


def piE_apply(W, E, mR, d):
    """apply Pi_E (pattern projector on R-sites, two copies) to a two-copy vector W (d^mR x d^mR)."""
    X = W.reshape((d,) * (2 * mR))
    for j in range(mR):
        Xs = np.swapaxes(X, j, mR + j)
        X = (X - Xs) / 2 if (E >> j) & 1 else (X + Xs) / 2
    return X.reshape(d ** mR, d ** mR)


def BpR_vec(W, piU, mR, d, t):
    """B'_R[W] = sum_E beta^|E| sqrt(piU_E) ||Pi_E W||  for a two-copy vector W."""
    if mR == 0:
        return abs(W.reshape(-1)[0]) * np.sqrt(piU[0])
    b = hl.beta(t); pc = L.popcount(mR)
    return sum((b ** pc[E] if pc[E] > 0 else 1.0) * np.sqrt(max(piU[E], 0)) * np.linalg.norm(piE_apply(W, E, mR, d))
               for E in range(1 << mR))


def instance(rng, k, mR, d, base, chimode):
    m = k + mR
    a = []; b = []
    for _ in range(k):
        x, y = hl.rand_onb_pair(d, rng); a.append(x); b.append(y)
    if base == 'eq':
        p = hl.rand_unit(d ** mR, rng) if chimode != 'prodbase' else hl.kron_list([hl.rand_unit(d, rng) for _ in range(mR)])
        q0 = q1 = p
    elif base == 'one':
        q0 = hl.rand_unit(d, rng); q1 = hl.rand_unit(d, rng)
        if chimode == 'orthbase':
            q1 = q1 - np.vdot(q0, q1) * q0; q1 /= np.linalg.norm(q1)
    else:
        q0 = q1 = np.array([1.0 + 0j])
    phi0 = np.kron(hl.kron_list(a), q0); phi1 = np.kron(hl.kron_list(b), q1)
    D = d ** m
    if chimode in ('rand', 'prodbase', 'orthbase'):
        c0 = hl.rand_unit(D, rng); c1 = hl.rand_unit(D, rng)
    elif chimode == 'nearphi':      # chi0 ~ phi0, chi1 ~ phi1 (zero-energy region)
        e = 10 ** rng.uniform(-3, -0.5)
        c0 = phi0 + e * hl.rand_unit(D, rng); c1 = phi1 + e * hl.rand_unit(D, rng)
    elif chimode == 'anch0':        # chi0 = phi0
        c0 = phi0.copy(); c1 = hl.rand_unit(D, rng)
    elif chimode == 'swap':         # chi0 ~ phi1, chi1 ~ phi0 (crossed)
        c0 = phi1 + 0.3 * hl.rand_unit(D, rng); c1 = phi0 + 0.3 * hl.rand_unit(D, rng)
    elif chimode == 'ghz':          # GHZ-like superpositions of phi0, phi1
        c0 = phi0 + rng.uniform(-1, 1) * phi1 + 0.05 * hl.rand_unit(D, rng)
        c1 = phi1 + rng.uniform(-1, 1) * phi0 + 0.05 * hl.rand_unit(D, rng)
    c0 = c0 / np.linalg.norm(c0); c1 = c1 / np.linalg.norm(c1)
    return m, a, b, q0, q1, phi0, phi1, c0, c1


def check(rng, k, mR, d, base, chimode, t, out):
    m, a, b, q0, q1, phi0, phi1, c0, c1 = instance(rng, k, mR, d, base, chimode)
    sh = (d,) * m
    q = L.quantities(*[v.reshape(sh) for v in (phi0, phi1, c0, c1)], m, d, t)
    Z = q['Z']; e00 = float(np.real(q['e00'])); e11 = float(np.real(q['e11']))
    Bpr = hl.Bp(np.real(q['piU']), np.real(q['piV']), m, t); Bfull = float(np.real(q['B']))
    DR = d ** mR
    C0 = c0.reshape(d ** k, DR); C1 = c1.reshape(d ** k, DR)
    # chi(x) for x in {0,1}^K :  <x| = (x) (a_j or b_j)^dag
    def bra(x):
        return hl.kron_list([(b[j] if x[j] else a[j]) for j in range(k)])
    comp = {}
    for x in itertools.product([0, 1], repeat=k):
        comp[x] = (bra(x).conj() @ C0, bra(x).conj() @ C1)
    x0 = tuple([0] * k); x1 = tuple([1] * k)
    xi0 = comp[x0][0]; xi1 = comp[x1][1]
    shR = (d,) * mR
    Zp = hl.Zf(q0.reshape(shR), q1.reshape(shR), xi0.reshape(shR), xi1.reshape(shR), mR, d, t)
    out['MZ'] = max(out.get('MZ', -1e9), abs(Z - (-t) ** k * Zp))
    E0 = lambda u: hl.En(q0.reshape(shR), u.reshape(shR), mR, d, t)
    E1 = lambda u: hl.En(q1.reshape(shR), u.reshape(shR), mR, d, t)
    nrm = lambda u: np.linalg.norm(u)
    A = {}; Cc = {}
    for x in comp:
        h = sum(x)
        xbar = tuple(1 - xx for xx in x)
        A[x] = (1 + t) ** h * E0(comp[x][0]) + ((1 + t) ** h - 1) * nrm(comp[x][0]) ** 2
        Cc[x] = (1 + t) ** h * E1(comp[xbar][1]) + ((1 + t) ** h - 1) * nrm(comp[xbar][1]) ** 2
    out['ME0'] = max(out.get('ME0', -1e9), sum(A.values()) - e00)
    out['ME1'] = max(out.get('ME1', -1e9), sum(Cc.values()) - e11)
    bt = hl.beta(t)
    om = lambda x: ((1 + bt) / 2) ** (k - sum(x)) * ((1 - bt) / 2) ** sum(x)
    piUR = hl.law(q0.reshape(shR), q1.reshape(shR), mR, d) if mR > 0 else np.array([1.0])
    W = sum(om(x) * np.outer(comp[x][0], comp[tuple(1 - xx for xx in x)][1]) for x in comp)
    mb1 = BpR_vec(W, piUR, mR, d, t)
    out['MB1'] = max(out.get('MB1', -1e9), mb1 - Bpr)
    BR0 = BpR_vec(np.outer(xi0, xi1), piUR, mR, d, t)
    rest = sum(om(x) * nrm(comp[x][0]) * nrm(comp[tuple(1 - xx for xx in x)][1]) for x in comp if x != x0)
    mb2 = om(x0) * BR0 - rest
    out['MB2'] = max(out.get('MB2', -1e9), mb2 - mb1)
    ecoef = 1.0 if base in ('one', 'none') else 1.0 / t
    out['MU'] = max(out.get('MU', -1e9), abs(Zp) - BR0 - ecoef * np.sqrt(max(E0(xi0), 0) * max(E1(xi1), 0)))
    chain = t ** k * (BR0 + np.sqrt(max(E0(xi0), 0) * max(E1(xi1), 0)) / t)
    out['MZc'] = max(out.get('MZc', -1e9), abs(Z) - chain)
    final = Bpr + rest + t ** (k - 1) * np.sqrt(max(E0(xi0), 0) * max(E1(xi1), 0))
    out['MC1'] = max(out.get('MC1', -1e9), chain - final)
    out['MC2'] = max(out.get('MC2', -1e9), final - (Bpr + np.sqrt(sum(A.values()) * sum(Cc.values())) / t))
    out['PK'] = max(out.get('PK', -1e9), abs(Z) - Bpr - np.sqrt(max(e00, 0) * max(e11, 0)) / t)
    if base in ('one', 'none') and t >= 0.5:
        out['P1'] = max(out.get('P1', -1e9), abs(Z) - Bpr - np.sqrt(max(e00, 0) * max(e11, 0)))
    out['O1'] = max(out.get('O1', -1e9), t * abs(Z) - t * Bfull - np.sqrt(max(e00, 0) * max(e11, 0)))
    return out


if __name__ == '__main__':
    rng = np.random.default_rng(2026)
    print(__doc__.split('\n')[0])
    configs = [(1, 0, 2, 'none'), (2, 0, 2, 'none'), (3, 0, 2, 'none'), (4, 0, 2, 'none'), (2, 0, 3, 'none'),
               (1, 1, 2, 'one'), (2, 1, 2, 'one'), (3, 1, 2, 'one'), (1, 1, 3, 'one'), (2, 1, 3, 'one'),
               (1, 1, 2, 'eq'), (1, 2, 2, 'eq'), (2, 2, 2, 'eq'), (1, 3, 2, 'eq'), (2, 1, 3, 'eq'), (1, 2, 3, 'eq')]
    modes = ['rand', 'nearphi', 'anch0', 'swap', 'ghz', 'prodbase', 'orthbase']
    for (k, mR, d, base) in configs:
        ts = [0.3, 0.5, 2 / 3, 1 / np.sqrt(2)] + ([0.9, 1.0] if base != 'eq' else [])
        for t in ts:
            out = {}
            n = 0
            for cm in modes:
                for _ in range(6 if d ** (k + mR) <= 16 else 3):
                    check(rng, k, mR, d, base, cm, t, out); n += 1
            print(f'|K|={k} |R|={mR} d={d} base={base:4s} t={t:.4f} ({n} inst): ' +
                  ' '.join(f'[{kk}] {vv:+.1e}' for kk, vv in out.items()), flush=True)


def tensor_check(rng, t, out):
    """[TPK] Corollary M.2: (Pk) quadruple of Theorem M  (x)  product quadruple  satisfies (Pk)."""
    k, mR, d = 1, 1, 2
    m1, a, b, q0, q1, p0, p1, c0, c1 = instance(rng, k, mR, d, 'eq', ['rand', 'nearphi', 'ghz'][int(rng.integers(3))])
    m2 = int(rng.integers(1, 3))
    base = [hl.rand_unit(d, rng) for _ in range(m2)]
    eps = 10 ** rng.uniform(-2, 0)
    nz = lambda z: (lambda w: w / np.linalg.norm(w))(z + eps * hl.rand_unit(d, rng))
    Q2 = [hl.kron_list([nz(z) for z in base]) for _ in range(4)]
    vs = [np.kron(x, y) for x, y in zip((p0, p1, c0, c1), Q2)]
    m = m1 + m2
    q = L.quantities(*[v.reshape((d,) * m) for v in vs], m, d, t)
    e = np.sqrt(max(float(np.real(q['e00'])), 0) * max(float(np.real(q['e11'])), 0))
    out['TPK'] = max(out.get('TPK', -1e9), abs(q['Z']) - hl.Bp(np.real(q['piU']), np.real(q['piV']), m, t) - e / t)


if __name__ == '__main__':
    rng = np.random.default_rng(11)
    for t in [0.5, 2 / 3, 1 / np.sqrt(2)]:
        out = {}
        for _ in range(60):
            tensor_check(rng, t, out)
        print(f'Corollary M.2 (Theorem-M quadruple, eq base, (x) product quadruple), t={t:.4f}, 60 inst: [TPK] {out["TPK"]:+.1e}')
