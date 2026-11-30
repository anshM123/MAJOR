"""S_n-symmetric version of brute2 (DPS level 2 + PPT of the extension) for n = 3, 4.
Variables: PSD blocks of Xi only for SORTED irrep sequences, symmetrised over the stabiliser;
all other blocks are obtained by permuting tensor factors.  Only sorted PT blocks are tested
(the PT'd Xi is again S_n-invariant, so the other PT blocks are unitarily equivalent)."""
import numpy as np, itertools, cvxpy as cp
from math import comb
import brute2
from brute2 import kron_all
from four import level1_cons

def factor_perm_matrix(dims, perm):
    """matrix P with P (v_0 x v_1 x ... ) = (v_perm...) : output factor t = input factor perm[t]."""
    D = int(np.prod(dims))
    P = np.zeros((D, D))
    out_dims = [dims[p] for p in perm]
    for idx in itertools.product(*[range(d) for d in dims]):
        a = np.ravel_multi_index(idx, dims)
        b = np.ravel_multi_index([idx[p] for p in perm], out_dims)
        P[b, a] = 1
    return P

def sorted_rep(seq):
    """seq = (l, s1..sn) -> (sorted seq, perm) s.t. block(seq) = P block(sorted) P^T."""
    sites = list(seq[1:])
    order = sorted(range(len(sites)), key=lambda i: sites[i])   # sorted position t holds original site order[t]
    srt = (seq[0],) + tuple(sites[i] for i in order)
    # original site i sits at sorted position pos[i]
    pos = {o: t for t, o in enumerate(order)}
    return srt, [0] + [1 + pos[i] for i in range(len(sites))]

def build(n):
    L, Sd, Mx, Minv, infox, TB, infoB, TA, infoA = brute2.prep(n)
    dimL = [m[0].shape[0] for m in L['rho']]; dimS = [m[0].shape[0] for m in Sd['rho']]
    # variables for sorted blocks
    sorted_seqs = sorted({sorted_rep(seq)[0] for seq, d in infox})
    var = {}; nvar = 0
    for sq in sorted_seqs:
        dims = [dimL[sq[0]]] + [dimS[s] for s in sq[1:]]
        Sm = kron_all([L['rS'][sq[0]]] + [Sd['rS'][s] for s in sq[1:]])
        w, v = np.linalg.eigh((Sm + Sm.T) / 2)
        V = v[:, w > 0.5]
        # stabiliser permutations of the site factors
        stab = []
        sites = sq[1:]
        for p in itertools.permutations(range(n)):
            if all(sites[p[t]] == sites[t] for t in range(n)):
                stab.append(factor_perm_matrix(dims, [0] + [1 + p[t] for t in range(n)]))
        var[sq] = dict(V=V, stab=stab, dims=dims, off=nvar, k=V.shape[1])
        nvar += V.shape[1] ** 2
    # G: block-entry vector (in infox order) as linear map of y (concatenated vec(Y_sorted))
    rows = []
    for seq, d in infox:
        srt, perm = sorted_rep(seq)
        info = var[srt]
        if info['k'] == 0:
            rows.append(np.zeros((d * d, nvar))); continue
        P = factor_perm_matrix(info['dims'], perm)
        # perm maps sorted-position ordering -> original? we built P so that output factor t = input factor perm[t]
        # block(seq) = Pinv? determine numerically below
        k = info['k']; V = info['V']
        Gs = np.zeros((d * d, nvar))
        # Z_sorted = avg_s s V Y V^T s^T ; block(seq) = P^T Z P  (P maps original->sorted? see check)
        for a in range(k):
            for b in range(k):
                Eab = np.zeros((k, k)); Eab[a, b] = 1
                Z = sum(s @ V @ Eab @ V.T @ s.T for s in info['stab']) / len(info['stab'])
                B = P @ Z @ P.T
                Gs[:, info['off'] + a * k + b] = B.ravel()
        rows.append(Gs)
    G = np.vstack(rows)
    return L, Sd, Minv, infox, TB, infoB, TA, infoA, var, nvar, G

def solve(n, mode, target=None, M=None, sigma=None, pptA=True, pptB=True, ppt1=True, law=False, built=None):
    L, Sd, Minv, infox, TB, infoB, TA, infoA, var, nvar, G = built or build(n)
    Ys = {}; parts = []
    for sq, info in var.items():
        if info['k']:
            Ys[sq] = cp.Variable((info['k'], info['k']), PSD=True)
    y = cp.hstack([cp.vec(Ys[sq], order='C') for sq in var if var[sq]['k']])
    XiMap = Minv @ G
    cons = []
    def sorted_rows(Tm, info):
        out = []; off = 0
        for seq, dim in info:
            if tuple(seq[1:]) == tuple(sorted(seq[1:])):
                out.append((off, dim))
            off += dim * dim
        return out
    for Tm, info, flag in ((TB, infoB, pptB), (TA, infoA, pptA)):
        if not flag: continue
        TG = Tm @ G
        for off, dim in sorted_rows(Tm, info):
            E = cp.reshape(TG[off:off + dim * dim] @ y, (dim, dim), order='C')
            cons.append((E + E.T) / 2 >> 0)
    xi = XiMap @ y
    Ak = [0] * (n + 1); Ck = [0] * (n + 1)
    for T in itertools.product([0, 1], repeat=n):
        for nu, tl in (('P', L['tP']), ('Q', L['tQ'])):
            v = kron_all([tl[None, :]] + [(Sd['tP'] if t else Sd['tQ'])[None, :] for t in T]).ravel()
            if nu == 'P': Ak[sum(T)] = Ak[sum(T)] + v @ xi
            else: Ck[sum(T)] = Ck[sum(T)] + v @ xi
    A = cp.hstack(Ak); Cq = cp.hstack(Ck)
    cons += [cp.sum(A) == 1, cp.sum(Cq) == 3]
    if ppt1: cons += level1_cons(A, Cq, n)
    if M is not None: cons += [A[k] == 0 for k in range(M + 1, n + 1)]
    if mode == 'dist':
        A0, C0 = target
        obj = cp.Minimize(cp.norm1(A - A0) + (0 if law else cp.norm1(Cq - C0) / 3))
    elif mode == 'maxP1': obj = cp.Maximize(A[1])
    elif mode == 'minr': obj = cp.Minimize(sum((-sigma) ** k * A[k] for k in range(n + 1)))
    prob = cp.Problem(obj, cons)
    try:
        prob.solve(solver='CLARABEL')
    except Exception:
        prob.solve(solver='SCS', eps=1e-8, max_iters=100000)
    return prob.status, prob.value, A.value, Cq.value
