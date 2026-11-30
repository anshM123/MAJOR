"""Coefficient-form DPS level-2 relaxation (small n) WITH partial transposes on the extension.

Xi in Alg_L (x) Alg^{(x)n} (twirled), real.  Constraints:
  Xi >= 0, Xi S = Xi (Bose on L'B <-> L''B'), Tr_{L''B'} Xi = omega_tw  (pattern data),
  optional: Xi^{Gamma_{L''B'}} >= 0  ('pptB'),  Xi^{Gamma_{LA}} >= 0 ('pptA').
"""
import numpy as np, itertools, cvxpy as cp
from math import comb
from alg import site_data, irreps, ptrans

rng = np.random.default_rng(11)

def real_basis(d):
    B, PiI, S = site_data(d)
    return B, PiI, S

def irr_list(basis):
    return [W for W, mult in irreps(basis, rng)]

def setup(d):
    B, PiI, S = site_data(d)
    D = d ** 3
    # dual-ish data
    tP = np.array([np.trace(b @ PiI) for b in B])
    tQ = np.array([np.trace(b @ (np.eye(D) - PiI)) for b in B])
    # algebra irreps
    Ws = irr_list(B)
    rho = [[W.T @ b @ W for b in B] for W in Ws]
    rS = [W.T @ S @ W for W in Ws]
    # PT on strand 2 (B' / L'')
    BB = [ptrans(b, d, 3, [2]) for b in B]
    WsB = irr_list(BB)
    rhoB = [[W.T @ b @ W for b in BB] for W in WsB]
    # PT on strand 0 (A / L)
    BA = [ptrans(b, d, 3, [0]) for b in B]
    WsA = irr_list(BA)
    rhoA = [[W.T @ b @ W for b in BA] for W in WsA]
    return dict(B=B, tP=tP, tQ=tQ, rho=rho, rS=rS, rhoB=rhoB, rhoA=rhoA, nb=len(B))

def block_exprs(xi, reps_L, reps_S, n):
    """for each irrep sequence: matrix-valued affine expression sum_alpha xi_alpha kron(rho(B_alpha))."""
    out = []
    shapes = [len(reps_L)] + [len(reps_S)] * n
    for seq in itertools.product(*[range(s) for s in shapes]):
        mats = [reps_L[seq[0]]] + [reps_S[s] for s in seq[1:]]
        dim = int(np.prod([m[0].shape[0] for m in mats]))
        cols = []
        for alpha in itertools.product(*[range(len(m)) for m in mats]):
            K = np.ones((1, 1))
            for m, a in zip(mats, alpha):
                K = np.kron(K, m[a])
            cols.append(K.ravel())
        Mmat = np.array(cols).T  # dim^2 x ncoef
        E = cp.reshape(Mmat @ xi, (dim, dim), order='C')
        out.append((seq, E, dim))
    return out

def solve(n, mode, target=None, M=None, sigma=None, pptA=False, pptB=False, ppt1=True, solver='CLARABEL'):
    L = setup(2); Sd = setup(3)
    ncoef = L['nb'] * Sd['nb'] ** n
    xi = cp.Variable(ncoef)
    cons = []
    # PSD of Xi, with Bose constraint blockwise
    for seq, E, dim in block_exprs(xi, L['rho'], Sd['rho'], n):
        Sm = np.ones((1, 1))
        Sm = np.kron(Sm, L['rS'][seq[0]])
        for s in seq[1:]:
            Sm = np.kron(Sm, Sd['rS'][s])
        cons += [E == E.T, E @ Sm == E, (E + E.T) / 2 >> 0]
    if pptB:
        for seq, E, dim in block_exprs(xi, L['rhoB'], Sd['rhoB'], n):
            cons += [E == E.T, (E + E.T) / 2 >> 0]
    if pptA:
        for seq, E, dim in block_exprs(xi, L['rhoA'], Sd['rhoA'], n):
            cons += [E == E.T, (E + E.T) / 2 >> 0]
    # pattern data
    Ak = [0] * (n + 1); Ck = [0] * (n + 1); cT = {}
    for T in itertools.product([0, 1], repeat=n):
        vecs = [Sd['tP'] if t else Sd['tQ'] for t in T]
        for nu, tl in (('P', L['tP']), ('Q', L['tQ'])):
            v = tl
            for w in vecs:
                v = np.kron(v, w)
            cT[(nu, T)] = v @ xi
        k = sum(T)
        Ak[k] = Ak[k] + cT[('P', T)]
        Ck[k] = Ck[k] + cT[('Q', T)]
    A = cp.hstack(Ak); Cq = cp.hstack(Ck)
    # symmetric data: all T of same size equal
    for T in itertools.product([0, 1], repeat=n):
        k = sum(T)
        cons += [cT[('P', T)] == Ak[k] / comb(n, k), cT[('Q', T)] == Ck[k] / comb(n, k)]
    cons += [cp.sum(A) == 1, cp.sum(Cq) == 3]
    if ppt1:
        from four import level1_cons
        cons += level1_cons(A, Cq, n)
    if M is not None:
        cons += [A[k] == 0 for k in range(M + 1, n + 1)]
    if mode == 'dist':
        A0, C0 = target
        obj = cp.Minimize(cp.norm1(A - A0) + cp.norm1(Cq - C0) / 3)
    elif mode == 'maxP1':
        obj = cp.Maximize(A[1])
    elif mode == 'minr':
        obj = cp.Minimize(sum((-sigma) ** k * A[k] for k in range(n + 1)))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=solver)
    return prob.status, prob.value, A.value, Cq.value
