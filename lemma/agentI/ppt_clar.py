"""Agent I: exact-structure cross-check of ppt.py with Clarabel (explicit Gamma maps); feasible for n = 3.
usage: python3 ppt_clar.py n lams --obj Qp --iso 0 --pt all|none|j1|j2"""
import sys, time
sys.dont_write_bytecode = True
import numpy as np
import cvxpy as cp
import ppt

def run(n, lams, obj, iso, ptmode, verbose=False):
    P = ppt.Problem(n, lams, obj, iso, ptmode)
    cons = []
    tri = []
    t = cp.Variable()
    for li, Ld in enumerate(P.L):
        ms = [k['m'] for k in Ld.K1.kappas]
        offs = np.cumsum([0] + [m * (m + 1) // 2 for m in ms])
        D1 = offs[-1]
        y = cp.Variable(D1)
        Ys = []
        for ki, m in enumerate(ms):
            iu, sc = ppt.svec_scale(m)
            Y = cp.Variable((m, m), symmetric=True)
            cons.append(y[offs[ki]:offs[ki + 1]] == cp.multiply(sc, Y[iu[0], iu[1]]))
            cons.append(Y >> 0)
            Ys.append(Y)
        for ki, k in enumerate(Ld.K1.kappas):
            if k['triv']:
                tri.append((li, ki, y[offs[ki]:offs[ki + 1]]))
        if Ld.sites:
            # explicit Gamma: apply to svec basis
            cols = {s: [] for s in Ld.sites}
            for ki, m in enumerate(ms):
                iu, sc = ppt.svec_scale(m)
                for e in range(len(sc)):
                    Yb = [np.zeros((mm, mm)) for mm in ms]
                    Yb[ki][iu[0][e], iu[1][e]] += 1 / sc[e]
                    Yb[ki][iu[1][e], iu[0][e]] += 1 / sc[e] if iu[0][e] != iu[1][e] else 0
                    G = Ld.gam(Yb)
                    for s in Ld.sites:
                        cols[s].append(np.concatenate([Z.ravel() for Z in G[s]]))
            for s in Ld.sites:
                M = np.array(cols[s]).T          # (sum m'^2, D1)
                o = 0
                for k2 in Ld.K2[s].kappas:
                    m2 = k2['m']
                    blk = M[o:o + m2 * m2]; o += m2 * m2
                    cons.append(cp.reshape(blk @ y, (m2, m2), order='C') >> 0)
    # identity
    order = {(li, ki): sl for li, ki, sl in P.tidx}
    v = cp.hstack([dict(((a, b), yy) for a, b, yy in tri)[(li, ki)] for li, ki, sl in P.tidx])
    cons.append(P.A @ v == P.beta)
    obj_ = cp.Minimize(t) if __import__("os").environ.get("MINT") else cp.Maximize(t)
    cons.append(t == P.c @ P.x0 - P.g @ v)
    prob = cp.Problem(obj_, cons)
    t0 = time.time()
    import os
    if os.environ.get('SOLVER') == 'SCS':
        prob.solve(solver='SCS', verbose=verbose, eps_abs=1e-7, eps_rel=1e-7, max_iters=int(os.environ.get('MAXIT', '20000')))
    else:
        prob.solve(solver='CLARABEL', verbose=verbose)
    return prob.value, prob.status, time.time() - t0

if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int); ap.add_argument('lams')
    ap.add_argument('--obj', default='Qp'); ap.add_argument('--iso', type=int, default=0)
    ap.add_argument('--pt', default='all'); ap.add_argument('-v', action='store_true')
    a = ap.parse_args()
    lams = [tuple(int(c) for c in s) for s in a.lams.split(',')]
    val, st, tm = run(a.n, lams, a.obj, bool(a.iso), a.pt, a.v)
    print('CLARABEL n=%d lams=%s obj=%s iso=%d pt=%s: t* = %.6e (%s) %.0fs' % (a.n, a.lams, a.obj, a.iso, a.pt, val, st, tm), flush=True)
