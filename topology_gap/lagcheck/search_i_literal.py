"""Adversarial random search against claim (i) read literally:
      |I_A| <= 14 sqrt(b) + lambda_B(s+) + lambda_B(s-)      (lags of B at the projections of the
                                                               endpoints of I_A onto B)
over Hadamard surfaces with -1 <= K <= 0 built from flat patches (m = 1 + K in [0,1])."""
import sys, math, json
import numpy as np
from multiprocessing import Pool
from varcurv_lib import Surface, vlag, r0
from lag_analyze import endpoint

S8 = 8 * r0


def box(y, y1, y2, w):
    return 0.25 * (1 + np.tanh((y - y1) / w)) * (1 - np.tanh((y - y2) / w))


def make_m(par, d):
    def m(x, y):
        tot = 0 * x + 0 * y
        for (xc, wx, y1, y2, a) in par:
            tot = tot + a * np.exp(-((x - xc * d) / wx) ** 2) * box(y, y1, y2, 0.25)
        return np.clip(tot, 0, 1)
    return m


def quick(args):
    b, par = args
    d = 2 * math.asinh(math.exp(-b))
    try:
        S = Surface(make_m(par, d), d, Y=16.0)
        V = math.acosh(2 * math.sqrt(2) / math.sinh(d))
        tp, sp = endpoint(S, +1, tmax=10.0, iters=40)
        tm, sm = endpoint(S, -1, tmax=10.0, iters=40)
        if tp is None or tm is None:
            return None
        IA = tp - tm
        lamA = (abs(tp) - V, abs(tm) - V)
        lamB = []
        for s in (sp, sm):
            r, _ = S.rB(s)
            lamB.append(abs(s) - float(vlag(r, d)))
        slack = 14 * math.sqrt(b) + lamB[0] + lamB[1] - IA
        return dict(b=b, par=par, IA=IA, lamA=lamA, lamB=lamB, sp=sp, sm=sm, slack=slack,
                    caseC=(IA < S8 and b < 1), rel=IA / (14 * math.sqrt(b) + sum(lamB)))
    except Exception as e:
        return None


def rand_par(rng):
    n = rng.integers(1, 4)
    par = []
    for _ in range(n):
        xc = rng.choice([0.0, 0.15, 0.5, 0.85, 1.0, rng.uniform(0, 1)])
        wx = rng.uniform(0.1, 1.5)
        y1 = rng.uniform(-6, 5); y2 = y1 + rng.uniform(0.5, 8)
        a = rng.uniform(0.5, 1.0)
        par.append((float(xc), float(wx), float(y1), float(y2), float(a)))
    return par


if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    N = int(sys.argv[2]) if len(sys.argv) > 2 else 200
    jobs = [(float(10 ** rng.uniform(-3, -0.05)), rand_par(rng)) for _ in range(N)]
    with Pool(4) as P:
        res = [r for r in P.map(quick, jobs, chunksize=2) if r is not None]
    C = [r for r in res if r['caseC']]
    C.sort(key=lambda r: r['slack'])
    print("evaluated", len(res), "case C:", len(C))
    print("worst slack of literal (i) [violation if < 0]:")
    for r in C[:8]:
        print("  slack=%.4f  |I_A|=%.4f  b=%.4g  14sqrt(b)=%.4f lamA=(%.3f,%.3f) lamB=(%.3f,%.3f) s+-=(%.3f,%.3f)" % (
            r['slack'], r['IA'], r['b'], 14 * math.sqrt(r['b']), *r['lamA'], *r['lamB'], r['sp'], r['sm']))
    nv = sum(r['slack'] < 0 for r in C)
    print("violations:", nv)
    json.dump(C[:20], open("search_i_literal_seed%s.json" % (sys.argv[1] if len(sys.argv) > 1 else 1), "w"), indent=1)
