"""Click-law / conditioning diagnostics (HYBRID.md section 5) on near-minimisers of q_N over real strongly balanced
planes (agentIND/min_*.npy), N = 5, 7.  For C of rank <= 2: clicks X_i (doubled-site projection P_Omega) have
Pr(all of T click) = 3^{-|T|} ||Tr_T C||^2/||C||^2 and q_N(C)/||C||^2 = E[(-1/2)^K].  Conditioning on one site with the
product POVM of povm.py gives residual contractions <u|C|v> (no click) or Tr_s C (click), and the exact identity
q/||C||^2 = sum_y w_y (-1/2)^{click_y} ratio(C_y)."""
import sys, itertools, glob
import numpy as np
import povm

def ptrace(C, n, T):
    X = C.reshape((3,) * (2 * n))
    keep = [i for i in range(n) if i not in T]
    for s in sorted(T, reverse=True):
        X = np.trace(X, axis1=s, axis2=s + X.ndim // 2)
    m = len(keep)
    return X.reshape(3 ** m, 3 ** m)

def click_stats(C, n):
    nrm = np.vdot(C, C).real
    allc = {}
    for r in range(n + 1):
        for T in itertools.combinations(range(n), r):
            Y = ptrace(C, n, T) if T else C
            allc[T] = 3.0 ** (-r) * np.vdot(Y, Y).real / nrm
    # exact click law by inclusion-exclusion
    pk = np.zeros(n + 1)
    for T, v in allc.items():
        # Pr(exactly T) = sum_{U >= T} (-1)^{|U-T|} Pr(all U)
        pass
    for Tset in itertools.chain.from_iterable(itertools.combinations(range(n), r) for r in range(n + 1)):
        ex = 0.0
        rest = [i for i in range(n) if i not in Tset]
        for r in range(len(rest) + 1):
            for U in itertools.combinations(rest, r):
                ex += (-1) ** r * allc[tuple(sorted(Tset + U))]
        pk[len(Tset)] += ex
    p1 = np.array([allc[(i,)] for i in range(n)])
    cov = [allc[(i, j)] - p1[i] * p1[j] for i, j in itertools.combinations(range(n), 2)]
    ratio = sum(pk[k] * (-0.5) ** k for k in range(n + 1))
    return ratio, pk, p1.mean(), np.mean(cov) if cov else 0.0

def contract(C, n, s, u, v):
    X = C.reshape((3,) * (2 * n))
    X = np.tensordot(u.conj(), X, axes=([0], [s]))
    X = np.tensordot(X, v, axes=([n - 1 + s], [0]))
    return X.reshape(3 ** (n - 1), 3 ** (n - 1))

files = sys.argv[1:] or sorted(glob.glob('/home/user/MAJOR/lemma/agentIND/min_M*_bal_strong_*.npy'))
for f in files:
    X = np.load(f); n = int(round(np.log(X.shape[0]) / np.log(3)))
    Q, _ = np.linalg.qr(X); C = Q @ Q.T
    ratio, pk, dens, cov = click_stats(C, n)
    print(f'{f.split("/")[-1]}: N={n}  q/||Pi||^2 = {ratio:.4f}  click law {np.round(pk, 4)}  density {dens:.4f}  '
          f'mean pair cov {cov:.4f}')
    # condition on site 0
    tot = 0; rows = []
    nrm = np.vdot(C, C).real
    Y = ptrace(C, n, (0,)); wgt = np.vdot(Y, Y).real / (3 * nrm)
    r, _, d, cv = click_stats(Y, n - 1)
    rows.append(('click', wgt, r, d, cv)); tot += wgt * (-0.5) * r
    for (b, k, l, lam) in povm.ELEM:
        u = povm.B[b][:, k]; v = povm.B[b][:, l]
        Y = contract(C, n, 0, u, v); wgt = lam * np.vdot(Y, Y).real / nrm
        if wgt < 1e-12:
            continue
        r, _, d, cv = click_stats(Y, n - 1)
        rows.append(((b, k, l), wgt, r, d, cv)); tot += wgt * r
    print(f'   identity check: sum_y w_y (-1/2)^click ratio_y = {tot:.4f}')
    ws = np.array([x[1] for x in rows]); ds = np.array([x[3] for x in rows]); rs = np.array([x[2] for x in rows])
    print(f'   branches: {len(rows)}; residual density range [{ds[1:].min():.4f}, {ds[1:].max():.4f}] '
          f'(weighted mean {np.dot(ws[1:], ds[1:]) / ws[1:].sum():.4f}); residual ratios [{rs.min():.4f}, {rs.max():.4f}]')
