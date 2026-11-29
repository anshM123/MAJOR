"""Numerical test of Section 2(A)-(C) on explicit and random Hadamard metrics with -1 <= K <= 0.

usage: python3 run_tests.py [N] [seed]      (writes run_tests.json, prints a summary)
"""
import sys, math, json, time
import numpy as np
from multiprocessing import Pool
from varcurv_lib import Surface, r0
from lag_analyze import analyze

S8 = 8 * r0


def box(y, y1, y2, w):
    return 0.25 * (1 + np.tanh((y - y1) / w)) * (1 - np.tanh((y - y2) / w))


def family(name, rng, d):
    if name == "hyp":
        return (lambda x, y: 0 * x + 0 * y), {}
    if name == "rev":       # K = K(y): invariant under x-translation (surface of revolution profile G(y))
        a1, c1, w1, a2, c2, w2 = rng.uniform(0.3, 1), rng.uniform(0, 6), rng.uniform(0.3, 3), \
            rng.uniform(0, 1), rng.uniform(0, 6), rng.uniform(0.3, 3)
        p = dict(a1=a1, c1=c1, w1=w1, a2=a2, c2=c2, w2=w2)
        hv = lambda y: 0.5 * (1 + np.tanh(y / 0.1))       # smooth junction at y = 0
        return (lambda x, y: 0 * x + hv(y) * a1 * np.exp(-((y - c1) / w1) ** 2)
                + hv(-y) * a2 * np.exp(-((-y - c2) / w2) ** 2)), p
    if name == "flatcore":  # nearly flat band around sigma -> large lags
        L1, L2, a, w = rng.uniform(0, 4), rng.uniform(0, 4), rng.uniform(0.6, 1), rng.uniform(0.1, 1)
        p = dict(L1=L1, L2=L2, a=a, w=w)
        return (lambda x, y: 0 * x + a * box(y, -L1, L2, w)), p
    if name == "xonly":
        a, xc, w = rng.uniform(0.3, 1), rng.uniform(-0.2, 1.2) * d, rng.uniform(0.1, 1.5)
        p = dict(a=a, xc=xc, w=w)
        return (lambda x, y: a * np.exp(-((x - xc) / w) ** 2) + 0 * y), p
    if name == "bumps":
        n = rng.integers(1, 7)
        B = [(rng.uniform(-0.3, 1.3) * d, rng.uniform(-6, 6), rng.uniform(0.15, 1.5), rng.uniform(0.3, 4),
              rng.uniform(0.5, 4)) for _ in range(n)]
        p = dict(bumps=B)
        def m(x, y):
            s = 0 * x + 0 * y
            for (xc, yc, wx, wy, a) in B:
                s = s + a * np.exp(-((x - xc) / wx) ** 2 - ((y - yc) / wy) ** 2)
            return 1 - np.exp(-s)
        return m, p
    if name == "patch":     # flat patches hugging A or B (asymmetric)
        n = rng.integers(1, 4)
        P = []
        for _ in range(n):
            xc = float(rng.choice([0.0, 1.0, rng.uniform(0, 1)])) * d
            y1 = rng.uniform(-5, 4)
            P.append((xc, rng.uniform(0.1, 1.2), y1, y1 + rng.uniform(0.5, 7), rng.uniform(0.6, 1)))
        p = dict(patches=P)
        def m(x, y):
            s = 0 * x + 0 * y
            for (xc, wx, y1, y2, a) in P:
                s = s + a * np.exp(-((x - xc) / wx) ** 2) * box(y, y1, y2, 0.25)
            return np.clip(s, 0, 1)
        return m, p
    if name == "field":     # smooth random field squashed into [0,1]
        K = 12
        kx, ky = rng.normal(0, 2.0, K), rng.normal(0, 1.2, K)
        ph, amp = rng.uniform(0, 2 * np.pi, K), rng.normal(0, 1, K)
        off = rng.uniform(-2.5, 1.0)
        p = dict(off=off)
        def m(x, y):
            s = off + 0 * x + 0 * y
            for i in range(K):
                s = s + amp[i] * np.cos(kx[i] * x + ky[i] * y + ph[i])
            return 1 / (1 + np.exp(-2 * s))
        return m, p
    raise ValueError(name)


FAMS = ["hyp", "rev", "flatcore", "xonly", "bumps", "patch", "field"]


def job(args):
    i, seed = args
    rng = np.random.default_rng(seed)
    fam = FAMS[i % len(FAMS)]
    b = float(10 ** rng.uniform(-3, -0.01)) if rng.uniform() < 0.8 else float(rng.uniform(1, 3))
    d = 2 * math.asinh(math.exp(-b))
    mf, p = family(fam, rng, d)
    t0 = time.time()
    try:
        S = Surface(mf, d)
        o = analyze(S, extra_u=True)
        # extra: the projection lemma t+ - s+ <= min(E_b, d+2r0)
        if 'tp' in o:
            eps = math.sqrt(1 - math.cosh(d) ** 2 / 9)
            E = 2 * r0 * math.atanh(eps) + eps * (2 * r0 - d)
            o['proj_lemma_slack'] = min(E, d + 2 * r0) - max(o['tp'] - o['sp'], -o['tm'] + o['sm'])
    except Exception as e:
        o = dict(error=repr(e), b=b)
    o['fam'] = fam; o['seed'] = seed; o['time'] = time.time() - t0
    o['params'] = json.loads(json.dumps(p, default=float))
    return o


if __name__ == "__main__":
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 70
    seed0 = int(sys.argv[2]) if len(sys.argv) > 2 else 12345
    with Pool(4) as P:
        res = P.map(job, [(i, seed0 + i) for i in range(N)], chunksize=1)
    json.dump(res, open("run_tests_%d.json" % seed0, "w"), indent=1, default=float)
    print("run", N, "metrics, seed", seed0)
