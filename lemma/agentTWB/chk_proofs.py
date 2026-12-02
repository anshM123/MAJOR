"""Numerical checks of every step in PROOF.md.  Run: python3 -I chk_proofs.py  (from lemma/agentTWB/)."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, torch, itertools
import twb, sl
from fams import wst, zeros, ghz
rng = np.random.default_rng(7)
def rvec(D): z = rng.standard_normal(D) + 1j * rng.standard_normal(D); return z / np.linalg.norm(z)
def tt(x, m, d): return torch.tensor(np.asarray(x).reshape((d,) * m))
def spec(phi, chi, m, d, t):
    """e, Bspec, s, s', q (pattern distributions) for spectator pair."""
    X, Y = tt(phi, m, d), tt(chi, m, d)
    e, B, s, s2 = sl.parts(X, Y, m, t)
    subs = twb.subsets(m); T = {R: sl.trprod(X, Y, R, m) for R in subs}
    q = {E: 2.0 ** (-m) * sum((-1) ** len(set(R) & set(E)) * T[R] for R in subs) for E in subs}
    return e.item(), B.item(), {k: v.item() for k, v in s.items()}, {k: v.item() for k, v in s2.items()}, {k: v.item() for k, v in q.items()}

print('[B0] budget <= sum_K D^K D^K <= D_U D_V = 1 (orthonormal frames), t in [0,1]:')
worst = -9
for n, d in [(3, 2), (3, 3), (4, 2), (5, 2)]:
    for _ in range(5):
        U, V = twb.frame_np(*[rvec(d ** n) for _ in range(4)], n, d)
        P, DU, DV = twb.fast(U, V, n)
        BK = sum(np.sqrt(max(DU[K].item(), 0) * max(DV[K].item(), 0)) for K in DU)
        for t in [0, .3, 2 / 3, 1]:
            Bt = sum(t ** (len(K) - 1) * np.sqrt(max(DU[K].item(), 0) * max(DV[K].item(), 0)) for K in DU)
            worst = max(worst, Bt - BK, BK - 1)
print(f'     max(B_t - B_DK, B_DK - 1) = {worst:.2e}  (<= 0)')

print('[GHZ] GHZ_n: F = -2 t^{n-1}, B_t = ((1+t)^n-(1-t)^n)/(2^n t);  (2t)^n <= (1+t)^n - (1-t)^n:')
for n in [3, 4, 5, 6, 7]:
    U, V = twb.frame_np(zeros(n), ghz(n) * 0 + twb.ket('1' * n), zeros(n), twb.ket('1' * n), n, 2)
    for t in [0.5, 2 / 3, 0.9]:
        lhs, B = twb.quantities(U, V, n, t)
        print(f'     n={n} t={t:.3f}: F={lhs.item():+.6f} ({-2*t**(n-1):+.6f})  B={B.item():.6f} ({((1+t)**n-(1-t)**n)/(2**n*t):.6f})  slack={lhs.item()+2*B.item():+.4f}')

print('[A] spectator reduction: core (n_c sites) (x) spectator (m sites):  F = 2e/t + (1+e) F_core,  B = B_core * B_spec,')
print('    AH: g(sum w P) >= 2e/t + (1+e) g(sum w P_core);  and identity  F+2B = (1+e)(F_c+2B_c) + 2[e/t - B_c(1+e-B_spec)]')
for (nc, m, d) in [(1, 2, 2), (2, 2, 2), (2, 1, 3), (1, 3, 2), (3, 2, 2)]:
    n = nc + m
    for t in [0.4, 2 / 3, 0.9]:
        Uc, Vc = [rvec(d ** nc) for _ in range(2)], [rvec(d ** nc) for _ in range(2)]
        phi, chi = rvec(d ** m), rvec(d ** m)
        Uc_t, Vc_t = twb.frame_np(*Uc, *Vc, nc, d)
        u = [np.kron(Uc_t[k].reshape(-1).numpy(), phi) for k in range(2)]; v = [np.kron(Vc_t[k].reshape(-1).numpy(), chi) for k in range(2)]
        U, V = twb.frame_np(*u, *v, n, d)
        F, B = twb.quantities(U, V, n, t); Fc, Bc = twb.quantities(Uc_t, Vc_t, nc, t)
        AH, _ = twb.quantities(U, V, n, t, 'AH'); AHc, _ = twb.quantities(Uc_t, Vc_t, nc, t, 'AH')
        e, Bs, *_ = spec(phi, chi, m, d, t)
        idF = abs(F.item() - (2 * e / t + (1 + e) * Fc.item())); idB = abs(B.item() - Bc.item() * Bs)
        ah = AH.item() - (2 * e / t + (1 + e) * AHc.item())
        idt = abs(F.item() + 2 * B.item() - ((1 + e) * (Fc.item() + 2 * Bc.item()) + 2 * (e / t - Bc.item() * (1 + e - Bs))))
        print(f'     nc={nc} m={m} d={d} t={t:.3f}: |F-formula|={idF:.1e} |B-formula|={idB:.1e} |identity|={idt:.1e}  AH-bound slack={ah:+.2e} (>=0)  B_c={Bc.item():.3f}<=1 B_spec={Bs:.3f}<=1')

print('[A-nec] one-site core a=b: CGSL_tw excess == AH_tw excess == SL gap  (F1-W_3, random spectators):')
for (m, d) in [(2, 2), (3, 2), (2, 3)]:
    n = m + 1; e0 = np.eye(d)
    for phi, chi in [(rvec(d ** m), rvec(d ** m)), (rvec(d ** m), rvec(d ** m))]:
        t = 0.7
        U, V = twb.frame_np(np.kron(e0[0], phi), np.kron(e0[1], phi), np.kron(e0[0], chi), np.kron(e0[1], chi), n, d)
        exC = twb.excess(U, V, n, t).item(); exA = twb.excess(U, V, n, t, 'AH').item()
        e, Bs, *_ = spec(phi, chi, m, d, t); gap = 1 - Bs - (1 - t) / t * e
        print(f'     m={m} d={d}: CGSL excess {exC:+.8f}  AH excess {exA:+.8f}  SL gap {gap:+.8f}')

print('[SL1] 1+e = sum_T q_T (1+2t)^{|T|};  c(Q) >= 0;  sum s = sum q = 1; s_E = 0 for odd E; B_spec <= 1:')
for (m, d) in [(2, 2), (3, 2), (4, 2), (2, 3), (3, 3)]:
    phi, chi = rvec(d ** m), rvec(d ** m); t = 0.6
    e, Bs, s, s2, q = spec(phi, chi, m, d, t)
    alt = sum(q[T] * (1 + 2 * t) ** len(T) for T in q) - 1
    X, Y = tt(phi, m, d), tt(chi, m, d); subs = twb.subsets(m); Tr = {R: sl.trprod(X, Y, R, m).item() for R in subs}
    cmin = min(sum((-1) ** len(R) * Tr[R] for R in subs if set(R) <= set(Q)) for Q in subs)
    print(f'     m={m} d={d}: |e - pattern form| = {abs(e-alt):.1e}, min c(Q) = {cmin:+.3e}, sum s-1 = {sum(s.values())-1:.1e}, '
          f'max|s_odd| = {max(abs(s[E]) for E in s if len(E)%2):.1e}, min q = {min(q.values()):+.1e}, B_spec = {Bs:.4f}')

print('[SL-1/2] q_0 <= sqrt(s_0 s_0\') and the chain  1-B <= 1-q_0 <= (1-t)e/t  for t <= 1/2 (random + structured, m up to 5):')
worst_cs = -9; worst_gap = -9
for (m, d) in [(2, 2), (3, 2), (4, 2), (5, 2), (2, 3), (3, 3)]:
    pairs = [(rvec(d ** m), rvec(d ** m)) for _ in range(6)]
    if d == 2: pairs += [(zeros(m), wst(m)), (ghz(m), ghz(m, -1)), (wst(m), ghz(m))]
    for phi, chi in pairs:
        e, Bs, s, s2, q = spec(phi, chi, m, d, 0.5)
        worst_cs = max(worst_cs, q[()] - np.sqrt(s[()] * s2[()]))
        worst_gap = max(worst_gap, (1 - Bs) - (1 - q[()]), (1 - q[()]) - e)   # t = 1/2: (1-t)/t = 1
print(f'     max (q_0 - sqrt(s0 s0\')) = {worst_cs:+.2e} (<=0);  max chain violation at t=1/2 = {worst_gap:+.2e} (<=0)')

print('[SL-3/4] m <= 4d/(d-1): X = 1 - (1/4) sum(1-P_j) <= s_0;  1 - sqrt(XY) <= (1/4) sum_j c_j;  sum_j c_j <= e/t:')
for (m, d) in [(5, 2), (6, 2), (8, 2), (4, 3), (6, 3)]:
    wx = -9; wc = -9; we = -9
    pairs = [(rvec(d ** m), rvec(d ** m)) for _ in range(3)]
    if d == 2: pairs += [(zeros(m), wst(m)), (ghz(m), ghz(m, -1)), (wst(m), ghz(m))]
    for phi, chi in pairs:
        t = 0.75
        X, Y = tt(phi, m, d), tt(chi, m, d)
        Pj = [sl.trprod(X, X, (j,), m).item() for j in range(m)]; Pj2 = [sl.trprod(Y, Y, (j,), m).item() for j in range(m)]
        cj = [1 - sl.trprod(X, Y, (j,), m).item() for j in range(m)]
        e, Bs, s, s2, q = spec(phi, chi, m, d, t)
        Xv = 1 - 0.25 * sum(1 - p for p in Pj); Yv = 1 - 0.25 * sum(1 - p for p in Pj2)
        wx = max(wx, Xv - s[()], Yv - s2[()])
        wc = max(wc, (1 - np.sqrt(max(Xv, 0) * max(Yv, 0))) - 0.25 * sum(cj))
        we = max(we, sum(cj) - e / t, (1 - Bs) - (1 - t) / t * e)
    print(f'     m={m} d={d} (kappa0 = {1 - m*(d-1)/(4*d):+.3f}): max(X - s0) = {wx:+.1e}, max(1-sqrt(XY) - sum c/4) = {wc:+.1e}, '
          f'max(sum c - e/t, SL gap at 3/4) = {we:+.1e}')
