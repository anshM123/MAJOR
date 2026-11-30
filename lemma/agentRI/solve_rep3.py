"""Solve the three-replica relaxation (rep3.py) for min q_N over strongly balanced rank-two projectors.
usage: python3 solve_rep3.py N [flags]   flags: nobal3 (drop three-replica balance), nocap (drop Pi^2(x)I - Pi^3 >= 0),
       noL3 (drop Lambda^3 = 0), real (T invariant under tau -> tau^{-1}; valid WLOG anyway)"""
import sys, time, os, pickle, itertools
import numpy as np
import cvxpy as cp
import rep3 as R
import enum_lp as E


def balance_values():
    """T(tau at one site, sigma at all others) for a strongly balanced plane: computed on span{g, h}, N = 3."""
    g = np.zeros(27); h = np.zeros(27)
    for a in range(3):
        g[9 * a + 3 * a + a] = 1 / np.sqrt(3)
    for (a, b, c) in ((0, 1, 2), (1, 2, 0), (2, 0, 1)):
        h[9 * a + 3 * b + c] = 1 / np.sqrt(3)
    Pi = np.outer(g, g) + np.outer(h, h)
    vals = {}
    for t in range(6):
        for s in range(6):
            vals[(t, s)] = R.T_explicit(Pi, 3, (R.PERMS[t], R.PERMS[s], R.PERMS[s])).real
    # cross-check with a second balanced plane: a random 2-dim subspace of the [[3,1,2]]_3 code is the same plane
    # class; instead check with sigma on two sites vs sigma on (others) for N = 3 only.
    return vals


def build(N):
    md = R.Rep3(N)
    cache = f'rep3_N{N}.pkl'
    if os.path.exists(cache):
        with open(cache, 'rb') as fh:
            blocks = pickle.load(fh)
    else:
        blocks = md.blocks()
        with open(cache, 'wb') as fh:
            pickle.dump(blocks, fh)
    return md, blocks


def solve(N, flags=(), solver="CLARABEL", verbose=False):
    if "scs" in flags: solver = "SCS"
    t0 = time.time()
    md, blocks = build(N)
    M = md.M
    print(f'N={N}: M={M}, {len(blocks)} blocks, build {time.time()-t0:.1f}s', flush=True)
    T = cp.Variable(M)
    cons = []
    # symmetries: conjugation by S_3, inversion
    maps = [md.conj_map(s) for s in range(1, 6)] + [md.inv_map()]
    seen = set()
    for mp in maps:
        for i in range(M):
            j = mp[i]
            if j != i and (min(i, j), max(i, j)) not in seen:
                seen.add((min(i, j), max(i, j)))
                cons.append(T[i] == T[j])
    # moments
    def cvec(d):
        c = [0] * 6
        for k, v in d.items():
            c[k] = v
        return md.vec(c)
    cons += [T[cvec({0: N})] == 8, T[cvec({1: N})] == 4, T[cvec({4: N})] == 2]
    # Lambda^3
    if 'noL3' not in flags:
        lm = [md.left_mult(s) for s in range(6)]
        rows = set()
        for i in range(M):
            key = tuple(sorted(lm[s][i] for s in range(6)))
            if key in rows:
                continue
            rows.add(key)
            v = np.zeros(M)
            for s in range(6):
                v[lm[s][i]] += R.SGN[s]
            if abs(v).max() > 0:
                cons.append(v @ T == 0)
    # strong balance
    if 'nobal3' not in flags:
        bv = balance_values()
        for (t, s), val in bv.items():
            c = [0] * 6; c[s] += N - 1; c[t] += 1
            cons.append(T[md.vec(c)] == val)
    # two-replica marginal <-> enumerator A
    A = cp.Variable(N + 1)
    for k in range(N + 1):
        coef = [2 * 3.0 ** (-k) * 4 / comb(N, k) * comb(N - j, k - j) if j <= k else 0 for j in range(N + 1)]
        cons.append(T[md.two_replica_index(k)] == np.array(coef) @ A)
    Bm = 2 / 3 ** N * E.transform(N, 1, 8, 1, -1)
    Sh = E.transform(N, 4, 2, 1, -1)
    cons += [A[0] == 1, A[1] == 0, (Bm @ A)[1] == 0, A >= 0, Bm @ A - A >= 0, Sh @ A >= 0, cp.sum(A) == 3 ** N / 2]
    # PSD blocks
    fams = [('Z', np.eye(M))]
    if 'nocap' not in flags:
        Mt = md.trace3_matrix()
        fams.append(('cap', Mt - np.eye(M)))
    nb = 0
    for mu, C, info in blocks:
        s = C.shape[0]
        Cf = C.reshape(s * s, M)
        for name, L in fams:
            Am = Cf @ L
            # scale rows for conditioning
            scale = 1.0 / max(1e-300, abs(Am).max())
            ex = (scale * Am) @ T
            if s == 1:
                cons.append(ex >= 0)
            else:
                X = cp.reshape(ex, (s, s), order='C')
                cons.append((X + X.T) / 2 >> 0)
                nb += 1
    qc = np.array([4 / 3 ** N * (-0.5) ** (N - j) for j in range(N + 1)])
    prob = cp.Problem(cp.Minimize(qc @ A), cons)
    t1 = time.time()
    kw = dict(eps=1e-7, max_iters=200000) if solver == "SCS" else {}
    prob.solve(solver=solver, verbose=verbose, **kw)
    print(f'N={N} flags={flags}: {prob.status}, min q = {prob.value:.6f} ({time.time()-t1:.1f}s, {nb} PSD blocks)',
          flush=True)
    print('  A =', np.round(A.value, 3))
    return prob.value, T.value, A.value


from math import comb

if __name__ == '__main__':
    N = int(sys.argv[1])
    solve(N, tuple(sys.argv[2:]))
