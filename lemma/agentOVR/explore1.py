"""Exploration 1: candidate superadditive splits of A = sum_T (lam^|T|-1) Q_T on the structured families.
excess of a split = -(sum of g(parts))/(2t) - B_t ; split valid on a frame iff <= 0.
 true : g(A)
 lvl  : sum_k (lam^k-1) g(Q^(k))           (level grouping)
 par  : g(A_even) + g(A_odd)
 lin  : g(Phi) + g(R), Phi = 2t(I-Q0) + 2t lam (N-(I-Q0)), R = sum_{k>=3} r_k Q^(k)   (linear-minorant split)
 sec  : sum_S t^|S| g(P_S)                   (CGSL_tw, sector split, reference)
"""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import ovr, twb
t = float(eval(sys.argv[1])) if len(sys.argv) > 1 else 2 / 3
lam = 1 + 2 * t
rng = np.random.default_rng(1)

def splits(Q, sU, sV, n):
    pc = ovr.popcount(n); g = ovr.gval
    B = ovr.Bt(sU, sV, n, t)
    lvl = [Q[pc == k].sum(0) for k in range(n + 1)]
    A = ovr.Aop(Q, n, t)
    I = np.eye(4); Q0 = Q[0]; N = sum(k * lvl[k] for k in range(n + 1))
    Phi = 2 * t * (I - Q0) + 2 * t * lam * (N - (I - Q0))
    r = [lam ** k - 1 - 2 * t - 2 * t * lam * (k - 1) if k >= 1 else 0 for k in range(n + 1)]
    R = sum(r[k] * lvl[k] for k in range(n + 1))
    Ae = sum((lam ** k - 1) * lvl[k] for k in range(0, n + 1, 2)); Ao = A - Ae
    out = dict(true=g(A), lvl=sum((lam ** k - 1) * g(lvl[k]) for k in range(1, n + 1)),
               par=g(Ae) + g(Ao), lin=g(Phi) + g(R), gPhi=g(Phi), gR=g(R))
    out = {k: (-v / (2 * t) - B if k in ('true', 'lvl', 'par', 'lin') else v) for k, v in out.items()}
    out['B'] = B
    return out

for n, d in [(3, 2), (4, 2), (5, 2), (6, 2), (3, 3)]:
    print(f'===== n={n} d={d} t={t:.4f}')
    fr = list(ovr.all_families(n, d).items()) + [('rand%d' % i, ovr.rand_frame(n, d, rng)) for i in range(2)]
    for nm, f in fr:
        Q, sU, sV = ovr.law_np(*f, n, d)
        o = splits(Q, sU, sV, n)
        print(f'{nm:14s} ' + ' '.join(f'{k}={v:+.4f}' for k, v in o.items()))
