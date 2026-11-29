"""Collision analysis for one Hadamard surface (see varcurv_lib.py): I_A, lags, four-point bound."""
import math
import numpy as np
from varcurv_lib import Surface, Dh, rh, vlag, phi, r0

TWO_R0 = 2 * r0
S8 = 8 * r0


def endpoint(S, sign, tmax=14.0, iters=50):
    """t_+ (sign=+1) or t_- (sign=-1): r_A(t) = 2 r0.  None if r_A <= 2r0 on [0, tmax]."""
    L, s = S.rA(sign * tmax)
    if L <= TWO_R0:
        return None, None
    lo, hi = 0.0, tmax
    for _ in range(iters):
        mid = 0.5 * (lo + hi)
        L, s = S.rA(sign * mid)
        if L > TWO_R0:
            hi = mid
        else:
            lo = mid
    t = sign * 0.5 * (lo + hi)
    L, s = S.rA(t)
    return t, s


def analyze(S, extra_u=True, nquad=24):
    d, b, k = S.d, S.b, S.k
    out = dict(d=d, b=b)
    V = math.acosh(2 * math.sqrt(2) / math.sinh(d))
    out['V'] = V
    tp, sp = endpoint(S, +1)
    tm, sm = endpoint(S, -1)
    if tp is None or tm is None:
        out['case'] = 'A(long, >14)'
        return out
    IA = tp - tm
    out.update(tp=tp, tm=tm, sp=sp, sm=sm, IA=IA)
    out['case'] = 'A' if IA >= S8 else ('B' if b >= 1 else 'C')
    lamA = (abs(tp) - V, abs(tm) - V)
    rBp, _ = S.rB(sp); rBm, _ = S.rB(sm)
    lamB = (abs(sp) - float(vlag(rBp, d)), abs(sm) - float(vlag(rBm, d)))
    out.update(lamA=lamA, lamB=lamB)
    # claims (i): literal (B-lags at projections) and A-lag identity
    out['i_lit_slack'] = 14 * math.sqrt(b) + lamB[0] + lamB[1] - IA
    out['i_A_slack'] = 2 * V + lamA[0] + lamA[1] - IA            # should be 0 (identity)
    # loss bound on I_A: int (1 - sinh(r_A/2))
    xg, wg = np.polynomial.legendre.leggauss(nquad)
    ts = 0.5 * (tp + tm) + 0.5 * IA * xg
    rs = np.array([S.rA(t)[0] for t in ts])
    Lbd = 0.5 * IA * float(np.sum(wg * (1 - np.sinh(np.minimum(rs, TWO_R0) / 2))))
    out['Lbd'] = Lbd
    out['Lbd_crude'] = (1 - math.exp(-b)) * IA
    # four-point bound at the prescribed u
    if b < 1:
        u = b + 0.5 * math.log(4 / b) + 12
    else:
        u = b + math.log(2)
    Dp, Dm = S.D(u), S.D(-u)
    Delta = 4 * u - Dp - Dm
    out.update(u=u, Dp=Dp, Dm=Dm, Delta=Delta)
    out['ii_A_slack'] = Delta - (2 * b + lamA[0] + lamA[1])
    out['ii_B_slack'] = Delta - (2 * b + lamB[0] + lamB[1])
    out['Dh_slack'] = (float(Dh(u, d)) - Dp, float(Dh(u, d)) - Dm)   # sigma-Fermi comparison
    rAu, _ = S.rA(u); rAm, _ = S.rA(-u)
    rBu, _ = S.rB(u); rBm2, _ = S.rB(-u)
    out['lemma_A_slack'] = (u + float(phi(vlag(rAu, d), d)) - Dp, u + float(phi(vlag(rAm, d), d)) - Dm)
    out['lemma_B_slack'] = (u + float(phi(vlag(rBu, d), d)) - Dp, u + float(phi(vlag(rBm2, d), d)) - Dm)
    out['lamA_u'] = (u - float(vlag(rAu, d)), u - float(vlag(rAm, d)))
    out['weight'] = Lbd / (math.sqrt(min(b, 1)) * Delta) if Delta > 0 else float('inf')
    # monotonicity / sign of lambda_A on a grid
    tg = np.linspace(0, max(abs(tp), abs(tm), 1.0) + 2, 12)[1:]
    la = [abs(t) - float(vlag(S.rA(t)[0], d)) for t in tg]
    lm = [abs(t) - float(vlag(S.rA(-t)[0], d)) for t in tg]
    out['lam_monotone'] = bool(np.all(np.diff(la) >= -1e-7) and np.all(np.diff(lm) >= -1e-7) and min(la + lm) >= -1e-7)
    # shadow of B on A: projection of B(+-Ssh)
    Ssh = S.Y - 3
    _, tau_p = S.rB(Ssh); _, tau_m = S.rB(-Ssh)
    out['shadow'] = (tau_p, tau_m)
    out['shadow_slack'] = min(tau_p, -tau_m) - math.log(1 / math.tanh(d / 2))
    # smallest u for which the four-point bound already gives 2b + lamA+ + lamA-
    if extra_u and b < 1:
        target = 2 * b + lamA[0] + lamA[1]
        lo, hi = 0.0, u
        if 4 * hi - S.D(hi) - S.D(-hi) >= target:
            for _ in range(14):
                mid = 0.5 * (lo + hi)
                if 4 * mid - S.D(mid) - S.D(-mid) >= target:
                    hi = mid
                else:
                    lo = mid
            out['u_min'] = hi
    return out
