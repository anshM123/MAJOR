# Theorem 2 chain, brute force from the definitions (own numpy code), arbitrary plane bases on A and B.
import numpy as np
from itertools import combinations
rng = np.random.default_rng(5)
eps = np.array([[0, 1], [-1, 0]], dtype=complex)
def cr(*s): return rng.standard_normal(s) + 1j * rng.standard_normal(s)
def two(x, y): return np.einsum('ab,cd->abcd', x, y)
def FA(T): return T.transpose(2, 1, 0, 3)
def FB(T): return T.transpose(0, 3, 2, 1)
def Lop(T, S):
    if 'A' in S: T = T - FA(T)
    if 'B' in S: T = T - FB(T)
    return T
def zeta(S, u0, u, v0, v): return np.vdot(two(u0, v), Lop(two(u, v0), S))
def E(S, x, y): T = two(x, y); return np.vdot(T, Lop(T, S)).real
def DA2(x, y): T = two(x, y); W = T - FA(T); W = W + FB(W); return 0.5 * np.vdot(T, W).real
def DB2(x, y): T = two(x, y); W = T - FB(T); W = W + FA(W); return 0.5 * np.vdot(T, W).real
def tn(M): return np.linalg.svd(M, compute_uv=False).sum()
def fro(M): return np.sqrt(np.sum(abs(M) ** 2))
def dp(P, Q): return np.trace(P) * np.trace(Q) - np.trace(P @ Q)
def S_(X0, X): return X0 @ eps @ X.T - X @ eps @ X0.T
def T_(X0, X): return X0.T @ eps @ X - X.T @ eps @ X0
def w(X, Y): return np.einsum('ab,cd,ac,bd->', X, Y, eps, eps)
def unitary(d): return np.linalg.qr(cr(d, d))[0]
def Zm(S, u0, us, v0, vs): return np.array([[zeta(S, u0, a, v0, b) for b in vs] for a in us])
def Mhat(u0, us, v0, vs):
    dB = u0.shape[1]; pl = list(combinations(range(dB), 2))
    Sb = lambda X0, X, p: S_(X0[:, list(p)], X[:, list(p)])
    return np.array([[dp(Sb(u0, a, p), Sb(v0, b, q)) for b in vs for q in pl] for a in us for p in pl])
def fam(f, x0, xs): return np.sqrt(sum(f(x0, x) for x in xs))
from collections import defaultdict
REC = defaultdict(list)
def rec(key, num, den, kind):
    if den > 1e-12: REC[(key, kind)].append(num / den)
W = dict(dec=0, mu=0, block=0, fs=np.inf, pinch=np.inf, Aside=np.inf, Bside=np.inf, AB=np.inf, cancel=np.inf, split=np.inf, final=np.inf)
cfgs = [(3, 3)] * 60 + [(2, 3)] * 15 + [(3, 4)] * 15 + [(4, 4)] * 10
for trial, (dA, dB) in enumerate(cfgs):
    K = int(rng.integers(1, 4))
    u0 = cr(dA, dB); v0 = cr(dA, dB); us = [cr(dA, dB) for _ in range(K)]; vs = [cr(dA, dB) for _ in range(K)]
    kind = trial % 5
    if kind == 1:  # Bell-like / max entangled anchors
        u0 = np.eye(dA, dB, dtype=complex); v0 = np.eye(dA, dB, k=1, dtype=complex) + np.eye(dA, dB, k=-1)
    if kind == 2:  # product anchors with overlap
        a = cr(dA); b = cr(dB); u0 = np.outer(a, b); v0 = np.outer(a + 0.5 * cr(dA), b + 0.5 * cr(dB))
    if kind == 3:  # near-u0 family, face u^1 = u0
        us = [u0.copy()] + [u0 * cr(1)[0] + 1e-2 * cr(dA, dB) for _ in range(K - 1)]
        vs = [v0.copy()] + [v0 * cr(1)[0] + 1e-2 * cr(dA, dB) for _ in range(K - 1)]
    Wa = unitary(dA); Wb = unitary(dB)
    if trial % 2 == 0: Wa = np.eye(dA); Wb = np.eye(dB)
    pa = list(combinations(range(dA), 2)); pb = list(combinations(range(dB), 2))
    Z = {S: Zm(S, u0, us, v0, vs) for S in ['A', 'B', 'AB']}
    E0 = {S: E(S, u0, v0) for S in Z}; E1 = {S: sum(E(S, a, b) for a in us for b in vs) for S in Z}
    DAU, DAV, DBU, DBV = fam(DA2, u0, us), fam(DA2, v0, vs), fam(DB2, u0, us), fam(DB2, v0, vs)
    slA = lambda X, al: Wa[:, list(al)].conj().T @ X            # (2, dB) slice, B in standard coords
    slB = lambda X, be: X @ Wb[:, list(be)].conj()               # (dA, 2) slice
    slJ = lambda X, al, be: Wa[:, list(al)].conj().T @ X @ Wb[:, list(be)].conj()
    # decompositions
    dec = 0
    dec = max(dec, abs(Z['A'] - sum(Zm('A', slA(u0, al), [slA(a, al) for a in us], slA(v0, al), [slA(b, al) for b in vs]) for al in pa)).max())
    dec = max(dec, abs(Z['B'] - sum(Zm('B', slB(u0, be), [slB(a, be) for a in us], slB(v0, be), [slB(b, be) for b in vs]) for be in pb)).max())
    dec = max(dec, abs(Z['AB'] - sum(Zm('AB', slJ(u0, al, be), [slJ(a, al, be) for a in us], slJ(v0, al, be), [slJ(b, al, be) for b in vs]) for al in pa for be in pb)).max())
    dec = max(dec, abs(DAU ** 2 - sum(fam(DA2, slA(u0, al), [slA(a, al) for a in us]) ** 2 for al in pa)))
    dec = max(dec, abs(E1['AB'] - sum(sum(E('AB', slJ(a, al, be), slJ(b, al, be)) for a in us for b in vs) for al in pa for be in pb)))
    W['dec'] = max(W['dec'], dec / (1 + abs(Z['A']).max()))
    # A-side: FS per alpha slice, in B-basis Wb  (data x^alpha @ conj(Wb) = B-coordinates)
    Acorr = 0; Aside_rhs = 0; slack_terms = []
    for al in pa:
        d0 = slA(u0, al) @ Wb.conj(); dv0 = slA(v0, al) @ Wb.conj()
        dus = [slA(a, al) @ Wb.conj() for a in us]; dvs = [slA(b, al) @ Wb.conj() for b in vs]
        ZAa = Zm('A', d0, dus, dv0, dvs); Mh = Mhat(d0, dus, dv0, dvs)
        r = fam(DA2, d0, dus) * fam(DA2, dv0, dvs) + np.sqrt(E('A', d0, dv0) * sum(E('A', a, b) for a in dus for b in dvs))
        rec('fs', r - tn(ZAa) - tn(Mh) / 4, r, kind)
        # sigma_J = diagonal (beta,beta) block of Mhat
        blocks = 0
        for jb, be in enumerate(pb):
            sig = np.array([[dp(S_(slJ(u0, al, be), slJ(a, al, be)), S_(slJ(v0, al, be), slJ(b, al, be))) for b in vs] for a in us])
            blk = Mh[jb::len(pb), jb::len(pb)]
            W['block'] = max(W['block'], abs(sig - blk).max() / (1 + abs(sig).max()))
            blocks += tn(blk); Acorr += fro(sig)
        rec('pinch', tn(Mh) - blocks, tn(Mh) if len(pb) > 1 else 0, kind)
    rA = DAU * DAV + np.sqrt(E0['A'] * E1['A'])
    rec('Aside', rA - tn(Z['A']) - Acorr / 4, rA, kind)
    Bcorr = sum(fro(np.array([[dp(T_(slJ(u0, al, be), slJ(a, al, be)), T_(slJ(v0, al, be), slJ(b, al, be))) for b in vs] for a in us])) for al in pa for be in pb)
    rB = DBU * DBV + np.sqrt(E0['B'] * E1['B'])
    rec('Bside', rB - tn(Z['B']) - Bcorr / 4, rB, kind)
    # AB: per block rank one and mu identity
    musum = 0
    for al in pa:
        for be in pb:
            j0, jv0 = slJ(u0, al, be), slJ(v0, al, be); jus = [slJ(a, al, be) for a in us]; jvs = [slJ(b, al, be) for b in vs]
            mu = np.array([[w(j0, jv0) * w(a, b) - w(a, jv0) * w(j0, b) for b in jvs] for a in jus])
            sig = np.array([[dp(S_(j0, a), S_(jv0, b)) for b in jvs] for a in jus]); tau = np.array([[dp(T_(j0, a), T_(jv0, b)) for b in jvs] for a in jus])
            W['mu'] = max(W['mu'], abs(mu - (sig + tau) / 4).max() / (1 + abs(mu).max()))
            # zeta_AB on block = conj(w(u0,v)) w(u,v0)
            ZJ = Zm('AB', j0, jus, jv0, jvs)
            W['mu'] = max(W['mu'], abs(ZJ - np.array([[np.conj(w(j0, b)) * w(a, jv0) for b in jvs] for a in jus])).max() / (1 + abs(ZJ).max()))
            musum += fro(mu)
    rAB = np.sqrt(E0['AB'] * E1['AB'])
    rec('AB', rAB + musum - tn(Z['AB']), rAB + musum, kind)
    rec('cancel', (Acorr + Bcorr) / 4 - musum, musum, kind)
    lhs = sum(tn(Z[S]) for S in Z)
    mid = DAU * DAV + DBU * DBV + sum(np.sqrt(E0[S] * E1[S]) for S in Z)
    DU = np.sqrt(sum(abs(np.vdot(u0, u0) * np.vdot(a, a)) - abs(np.vdot(u0, a)) ** 2 for a in us))
    DV = np.sqrt(sum(abs(np.vdot(v0, v0) * np.vdot(b, b)) - abs(np.vdot(v0, b)) ** 2 for b in vs))
    fin = DU * DV + np.sqrt(sum(E0.values()) * sum(E1.values()))
    rec('split', mid - lhs, mid, kind); rec('final', fin - mid, fin, kind)
for k in ['dec','mu','block']: print(f'{k:7s} {W[k]: .3e}')
kinds=['random','Bell-like anchors','product-overlap anchors','face u1=u0 + near-u0','random']
for key in ['fs','pinch','Aside','Bside','AB','cancel','split','final']:
    print(f'{key:7s}', '  '.join(f'k{kd}: {min(REC[(key,kd)]) if REC[(key,kd)] else float("nan"): .2e} (n={len(REC[(key,kd)])})' for kd in range(5)))
print('(dec, mu, block: max rel errors;  others: min relative gaps, need >= 0)')
