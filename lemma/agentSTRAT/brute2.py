"""Block-parametrised version of brute.py (no redundant equalities).  Same relaxation:
DPS level 2 (Bose-symmetric 2-extension on the L'B side) of the twirled doubled logical state,
optional PPT of the extension across L''B' (pptB) and across LA (pptA), plus level-1 vertex tests."""
import numpy as np, itertools, cvxpy as cp
from math import comb
from brute import setup
from four import level1_cons

def kron_all(ms):
    K = np.ones((1, 1))
    for m in ms: K = np.kron(K, m)
    return K

def full_map(reps_L, reps_S, n):
    """rows: entries of every block (in order), cols: coefficients xi."""
    shapes = [len(reps_L)] + [len(reps_S)] * n
    rows = []; info = []
    for seq in itertools.product(*[range(s) for s in shapes]):
        mats = [reps_L[seq[0]]] + [reps_S[s] for s in seq[1:]]
        dim = int(np.prod([m[0].shape[0] for m in mats]))
        cols = [kron_all([m[a] for m, a in zip(mats, alpha)]).ravel()
                for alpha in itertools.product(*[range(len(m)) for m in mats])]
        rows.append(np.array(cols).T)
        info.append((seq, dim))
    return np.vstack(rows), info

_cache = {}
def prep(n):
    if n in _cache: return _cache[n]
    L = setup(2); Sd = setup(3)
    Mx, infox = full_map(L['rho'], Sd['rho'], n)
    Minv = np.linalg.inv(Mx)
    MB, infoB = full_map(L['rhoB'], Sd['rhoB'], n)
    MA, infoA = full_map(L['rhoA'], Sd['rhoA'], n)
    _cache[n] = (L, Sd, Mx, Minv, infox, MB @ Minv, infoB, MA @ Minv, infoA)
    return _cache[n]

def solve(n, mode, target=None, M=None, sigma=None, pptA=False, pptB=False, ppt1=True, solver='CLARABEL', law=False):
    L, Sd, Mx, Minv, infox, TB, infoB, TA, infoA = prep(n)
    cons = []; parts = []
    for seq, dim in infox:
        Sm = kron_all([L['rS'][seq[0]]] + [Sd['rS'][s] for s in seq[1:]])
        w, v = np.linalg.eigh((Sm + Sm.T) / 2)
        V = v[:, w > 0.5]
        if V.shape[1] == 0:
            parts.append(np.zeros(dim * dim)); continue
        Y = cp.Variable((V.shape[1], V.shape[1]), PSD=True)
        parts.append(cp.vec(V @ Y @ V.T, order='C'))
    bv = cp.hstack(parts)
    xi = Minv @ bv
    def psd_blocks(Tm, info):
        out = []; off = 0
        e = Tm @ bv
        for seq, dim in info:
            E = cp.reshape(e[off:off + dim * dim], (dim, dim), order='C'); off += dim * dim
            out.append((E + E.T) / 2 >> 0)
        return out
    if pptB: cons += psd_blocks(TB, infoB)
    if pptA: cons += psd_blocks(TA, infoA)
    Ak = [0] * (n + 1); Ck = [0] * (n + 1); cT = {}
    for T in itertools.product([0, 1], repeat=n):
        for nu, tl in (('P', L['tP']), ('Q', L['tQ'])):
            v = kron_all([tl[None, :]] + [(Sd['tP'] if t else Sd['tQ'])[None, :] for t in T]).ravel()
            cT[(nu, T)] = v @ xi
        k = sum(T)
        Ak[k] = Ak[k] + cT[('P', T)]; Ck[k] = Ck[k] + cT[('Q', T)]
    A = cp.hstack(Ak); Cq = cp.hstack(Ck)
    for T in itertools.product([0, 1], repeat=n):
        k = sum(T)
        if 0 < k < n:
            cons += [cT[('P', T)] == Ak[k] / comb(n, k), cT[('Q', T)] == Ck[k] / comb(n, k)]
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
        prob.solve(solver=solver)
    except Exception:
        prob.solve(solver='SCS', eps=1e-7, max_iters=200000)
    return prob.status, prob.value, A.value, Cq.value
