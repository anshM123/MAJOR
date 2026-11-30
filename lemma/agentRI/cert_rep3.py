"""Exact-data three-replica relaxation (S_3 + walled partial transpose + covariance) for ((N,2,2))_3 codes, numeric
solve, and a rigorous rational lower bound on q_N from the rounded dual.

usage: python3 cert_rep3.py N [fam ...]   (families: Z cap PT PTcap COV COVcap; default all)

Primal (variables x = (T, A)):  min c.x  s.t.  E x = e,  G x >= 0,  F_b(x) >= 0 (PSD, homogeneous linear in x).
For any dual (lambda, mu >= 0, Y_b >= 0) and every GENUINE strongly balanced rank-two projector,
    q_N = c.x = lambda.e + mu.Gx + sum_b <Y_b, F_b(x)> + r.x >= lambda.e - sum_i |r_i| u_i,
r = c - E^T lambda - G^T mu - sum_b F_b^*(Y_b), and u_i bounds |x_i| on genuine points (|T| <= 8, 0 <= A_j <= C(N,j) 8^j).
"""
import sys, time, os, pickle, itertools
from fractions import Fraction as Fr
from math import comb
import numpy as np
import scipy.sparse as sps
import cvxpy as cp
import flint
import rep3 as R
import walled as W
import exact_blocks as EB
import enum_lp as E
from exact_lp_vertex import T_exact


def balance_values_exact():
    g = np.zeros(27, dtype=np.int64); h = np.zeros(27, dtype=np.int64)
    for a in range(3):
        g[9 * a + 3 * a + a] = 1
    for (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        h[9 * a + 3 * b + c] = 1
    vecs = [g.reshape(3, 3, 3), h.reshape(3, 3, 3)]
    vals = {}
    for t in range(6):
        for s in range(6):
            taus = (R.PERMS[t], R.PERMS[s], R.PERMS[s])
            letters = iter('abcdefghijklmnopqrstuvwxyz')
            inl = [[next(letters) for nu in range(3)] for i in range(3)]
            outl = [[None] * 3 for i in range(3)]
            for nu, p in enumerate(taus):
                for i in range(3):
                    outl[p[i]][nu] = inl[i][nu]
            spec = ','.join([''.join(inl[i]) for i in range(3)] + [''.join(outl[i]) for i in range(3)]) + '->'
            tot = 0
            for a in vecs:
                for b in vecs:
                    for c in vecs:
                        tot += int(np.einsum(spec, a, b, c, a, b, c))
            vals[(t, s)] = Fr(tot, 27)  # (1/sqrt3)^6
    return vals


def build(N, fams):
    md = R.Rep3(N)
    M = md.M; n = M + N + 1
    iA = lambda j: M + j
    eqs = []   # (dict, rhs)
    # symmetries
    maps = [md.conj_map(s) for s in range(1, 6)] + [md.inv_map()]
    seen = set()
    for mp in maps:
        for i in range(M):
            j = mp[i]
            if j != i and (min(i, j), max(i, j)) not in seen:
                seen.add((min(i, j), max(i, j)))
                eqs.append(({i: Fr(1), j: Fr(-1)}, Fr(0)))
    def cvec(d):
        c = [0] * 6
        for k, v in d.items():
            c[k] = v
        return md.vec(c)
    eqs += [({cvec({0: N}): Fr(1)}, Fr(8)), ({cvec({1: N}): Fr(1)}, Fr(4)), ({cvec({4: N}): Fr(1)}, Fr(2))]
    lm = [md.left_mult(s) for s in range(6)]
    rows = set()
    for i in (range(M) if 'noL3' not in fams else []):
        key = tuple(sorted(lm[s][i] for s in range(6)))
        if key in rows:
            continue
        rows.add(key)
        v = {}
        for s in range(6):
            v[lm[s][i]] = v.get(lm[s][i], 0) + R.SGN[s]
        v = {k: Fr(c) for k, c in v.items() if c != 0}
        if v:
            eqs.append((v, Fr(0)))
    bv = balance_values_exact()
    for (t, s), val in (bv.items() if 'nobal3' not in fams else []):
        c = [0] * 6; c[s] += N - 1; c[t] += 1
        eqs.append(({md.vec(c): Fr(1)}, val))
    for k in range(N + 1):
        d = {md.two_replica_index(k): Fr(1)}
        for j in range(k + 1):
            d[iA(j)] = d.get(iA(j), 0) - Fr(2 * 4 * comb(N - j, k - j), 3 ** k * comb(N, k))
        eqs.append((d, Fr(0)))
    TB = T_exact(N, 1, 8, 1, -1); TS = T_exact(N, 4, 2, 1, -1)
    BmE = [[Fr(2, 3 ** N) * TB[i][j] for j in range(N + 1)] for i in range(N + 1)]
    eqs.append(({iA(0): Fr(1)}, Fr(1)))
    eqs.append(({iA(1): Fr(1)}, Fr(0)))
    eqs.append(({iA(j): BmE[1][j] for j in range(N + 1) if BmE[1][j] != 0}, Fr(0)))
    eqs.append(({iA(j): Fr(1) for j in range(N + 1)}, Fr(3 ** N, 2)))
    ineq = []
    for j in range(N + 1):
        ineq.append({iA(j): Fr(1)})
        ineq.append({iA(i): BmE[j][i] - (1 if i == j else 0) for i in range(N + 1) if BmE[j][i] - (1 if i == j else 0) != 0})
        ineq.append({iA(i): TS[j][i] for i in range(N + 1) if TS[j][i] != 0})
    cobj = {iA(j): Fr(4, 3 ** N) * Fr(-1, 2) ** (N - j) for j in range(N + 1)}
    # linear maps (exact, sparse dict-of-dicts: out index -> {in index: coef})
    def ident():
        return {i: {i: Fr(1)} for i in range(M)}
    Mt = md.trace3_matrix()
    tr3 = {i: {j: Fr(Mt[i, j]).limit_denominator(10 ** 9) for j in np.nonzero(Mt[i])[0]} for i in range(M)}
    def sub(Lm, Ln):  # Lm - Ln
        out = {}
        for i in range(M):
            d = dict(Lm.get(i, {}))
            for j, c in Ln.get(i, {}).items():
                d[j] = d.get(j, 0) - c
            out[i] = {j: c for j, c in d.items() if c != 0}
        return out
    def compose(Lm, Ln):  # (Lm o Ln)
        out = {}
        for i in range(M):
            d = {}
            for k, c in Lm.get(i, {}).items():
                for j, c2 in Ln.get(k, {}).items():
                    d[j] = d.get(j, 0) + c * c2
            out[i] = {j: c for j, c in d.items() if c != 0}
        return out
    kap = W.kappa()['ABC']
    Km = {}
    for i, nn in enumerate(md.mons):
        c = [0] * 6
        for k in range(6):
            c[kap[k]] += nn[k]
        Km[i] = {md.idx[tuple(c)]: Fr(1)}
    cm = md.conj_map(2)
    Cj = {i: {cm[i]: Fr(1)} for i in range(M)}
    tr0 = compose(compose(Cj, tr3), Cj)
    I = ident()
    famdef = {'Z': ('S3', I), 'cap': ('S3', sub(tr3, I)), 'PT': ('PT', I), 'PTcap': ('PT', sub(tr3, I)),
              'COV': ('PT', Km), 'COVcap': ('PT', compose(Km, sub(tr0, I)))}
    blocks = []
    for kind in ('S3', 'PT'):
        use = [(nm, famdef[nm][1]) for nm in fams if nm in famdef and famdef[nm][0] == kind]
        if not use:
            continue
        eb = EB.ExactBlocks(N, kind)
        for info, Mp in eb.blocks():
            s = len(Mp)
            ent = [[{md.idx[tuple(mon)]: Fr(int(c.p), int(c.q)) for mon, c in Mp[a][b].to_dict().items()}
                    for b in range(s)] for a in range(s)]
            for nm, L in use:
                blocks.append((nm, info, ent, L))
    return md, n, eqs, ineq, cobj, blocks


def apply_L(entry, L):
    """entry: {monomial idx: coef} functional on moments m = L T  ->  functional on T."""
    out = {}
    for k, c in entry.items():
        for j, c2 in L.get(k, {}).items():
            out[j] = out.get(j, 0) + c * c2
    return {j: c for j, c in out.items() if c != 0}


def solve_and_certify(N, fams, solver='CLARABEL'):
    t0 = time.time()
    md, n, eqs, ineq, cobj, blocks = build(N, fams)
    print(f'N={N}: {n} variables, {len(eqs)} equalities, {len(ineq)} inequalities, {len(blocks)} blocks '
          f'(build {time.time()-t0:.0f}s)', flush=True)
    x = cp.Variable(n)
    def row(d):
        v = np.zeros(n)
        for k, c in d.items():
            v[k] = float(c)
        return v
    Eq = np.array([row(d) for d, _ in eqs]); ev = np.array([float(b) for _, b in eqs])
    Gm = np.array([row(d) for d in ineq])
    gs = 1 / np.abs(Gm).max(1)
    cons = [Eq @ x == ev, cp.multiply(gs, Gm @ x) >= 0]
    psd = []
    bdata = []
    for nm, info, ent, L in blocks:
        s = len(ent)
        F = [[apply_L(ent[a][b], L) for b in range(s)] for a in range(s)]
        mx = max((abs(float(c)) for a in range(s) for b in range(s) for c in F[a][b].values()), default=0)
        if mx == 0:
            continue
        sc = Fr(2) ** (-int(np.round(np.log2(mx))))
        Fl = np.zeros((s * s, n))
        for a in range(s):
            for b in range(s):
                for k, c in F[a][b].items():
                    Fl[a * s + b, k] = float(c * sc)
        if s == 1:
            con = Fl[0] @ x >= 0
        else:
            X = cp.reshape(Fl @ x, (s, s), order='C')
            con = (X + X.T) / 2 >> 0
        cons.append(con); psd.append(con); bdata.append((nm, info, F, sc, s))
    obj = row(cobj)
    prob = cp.Problem(cp.Minimize(obj @ x), cons)
    t1 = time.time()
    prob.solve(solver=solver)
    print(f'  solver {solver}: {prob.status}, value {prob.value:.6f} ({time.time()-t1:.0f}s)', flush=True)
    xv = x.value
    Av = xv[md.M:]
    print('  A =', np.round(Av, 3))
    # ---------- rigorous bound from the dual ----------
    lam_num = cons[0].dual_value; mu_num = cons[1].dual_value
    Ys = []
    for con, (nm, info, F, sc, s) in zip(psd, bdata):
        Y = np.atleast_2d(con.dual_value).astype(float)
        if s == 1:
            Y = np.array([[float(Y.flatten()[0])]])
        Ys.append(Y)
    res = certify(n, eqs, ineq, gs, cobj, bdata, Ys, mu_num, lam_num, md, N)
    return prob.value, res, xv


def rat(v, den=10 ** 12):
    return Fr(float(v)).limit_denominator(den)


def ldl_psd(Mq):
    """exact check that the rational symmetric matrix Mq (list of lists) is PSD with positive pivots (PD)."""
    s = len(Mq)
    A = [row[:] for row in Mq]
    for k in range(s):
        if A[k][k] <= 0:
            return False
        for i in range(k + 1, s):
            f = A[i][k] / A[k][k]
            for j in range(k, s):
                A[i][j] -= f * A[k][j]
    return True


def certify(n, eqs, ineq, gs, cobj, bdata, Ys, mu_num, lam_num, md, N):
    t0 = time.time()
    v = {k: Fr(c) for k, c in cobj.items()}
    def addto(d, coef):
        for k, c in d.items():
            v[k] = v.get(k, 0) - coef * c
    # inequalities: mu >= 0  (cvxpy dual for 'expr >= 0' is >= 0 with L = f - mu.expr)
    mu = [max(Fr(0), rat(m)) for m in np.atleast_1d(mu_num)]
    for m, d, g in zip(mu, ineq, gs):
        if m:
            addto(d, m * rat(g, 10 ** 15))
    # PSD duals: project to PD, rationalise, check exactly
    nbad = 0
    for Y, (nm, info, F, sc, s) in zip(Ys, bdata):
        Y = (Y + Y.T) / 2
        e, U = np.linalg.eigh(Y)
        e = np.maximum(e, 1e-11 * max(1.0, abs(e).max()))
        Yp = (U * e) @ U.T
        Yq = [[rat(Yp[a][b]) for b in range(s)] for a in range(s)]
        for a in range(s):
            for b in range(a):
                Yq[a][b] = Yq[b][a]
        if not ldl_psd(Yq):
            nbad += 1
            continue
        for a in range(s):
            for b in range(s):
                if Yq[a][b]:
                    # <Y, F> with symmetric part (X+X^T)/2 : sum_ab Y_ab F_ab
                    addto(F[a][b], Yq[a][b] * sc)
    # equalities: least-squares lambda then exact residual
    Eq = np.zeros((len(eqs), n))
    for i, (d, _) in enumerate(eqs):
        for k, c in d.items():
            Eq[i, k] = float(c)
    vv = np.zeros(n)
    for k, c in v.items():
        vv[k] = float(c)
    lam, *_ = np.linalg.lstsq(Eq.T, vv, rcond=None)
    lamq = [rat(l, 10 ** 14) for l in lam]
    r = dict(v)
    bound = Fr(0)
    for l, (d, b) in zip(lamq, eqs):
        if l:
            bound += l * b
            for k, c in d.items():
                r[k] = r.get(k, 0) - l * c
    M = md.M
    u = [Fr(8)] * M + [Fr(min(comb(N, j) * 8 ** j, 3 ** N // 2 + 1)) for j in range(N + 1)]
    err = sum(abs(c) * u[k] for k, c in r.items())
    lb = bound - err
    print(f'  certificate: dual value {float(bound):.6f}, residual penalty {float(err):.3e}, '
          f'rigorous lower bound q_N >= {float(lb):.6f}  ({nbad} PSD duals rejected; {time.time()-t0:.0f}s)', flush=True)
    return lb, bound, err


if __name__ == '__main__':
    N = int(sys.argv[1])
    fams = sys.argv[2:] or ['Z', 'cap', 'PT', 'PTcap', 'COV', 'COVcap']
    if all(f in ('noL3', 'nobal3') for f in fams):
        fams = fams + ['Z', 'cap', 'PT', 'PTcap', 'COV', 'COVcap']
    val, (lb, bd, err), xv = solve_and_certify(N, fams)
    with open(f'cert_N{N}_{"_".join(fams)}.pkl', 'wb') as fh:
        pickle.dump({'value': val, 'lb': lb, 'bound': bd, 'err': err, 'x': xv}, fh)
