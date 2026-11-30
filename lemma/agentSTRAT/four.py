"""S_n-symmetric DPS level-2 (Bose-symmetric 2-extension of the L'B side) relaxation of the twirled
doubled logical system, in Fourier (Schur-Weyl) block form.

Data of a rank-2 C = X Y^dag (X, Y isometries C^2 -> (C^3)^{(x)n}):
   A_k = sum_{|T|=k} <phi|N_T|phi> = (1/2) sum_{|T|=k} ||P_T C||^2      (C-direction click law, sum_k A_k = 1)
   Cq_k = sum_{|T|=k} Tr(N_T Q)                                        (rest of the logical Gram, sum = 3)
where N_T is the 4x4 Gram of P_T(x_a y_b^dag).  Level 1 (PPT of omega) = swap-sign vertex tests.
Level 2 = existence of a Bose-symmetric extension Xi (PSD) with Tr_{L''B'} Xi = omega_tw.
"""
import numpy as np, itertools, cvxpy as cp
from math import comb
from alg import site_data, irreps

rng = np.random.default_rng(7)

def symp(g, m):
    """Sym^m(g) on orthonormal symmetric basis |p> ~ e1^p e2^(m-p)."""
    if m == 0:
        return np.ones((1, 1), dtype=complex)
    out = np.zeros((m + 1, m + 1), dtype=complex)
    a = np.array([g[1, 0], g[0, 0]], dtype=complex)  # g e1 = g00 x + g10 y ; poly in x (y=1), low->high
    b = np.array([g[1, 1], g[0, 1]], dtype=complex)
    for p in range(m + 1):
        poly = np.array([1.0 + 0j])
        for _ in range(p):
            poly = np.convolve(poly, a)
        for _ in range(m - p):
            poly = np.convolve(poly, b)
        for pp in range(m + 1):
            out[pp, p] = poly[pp] * np.sqrt(comb(m, p) / comb(m, pp))
    return out

def Dj(g, m, twoj):
    return symp(g, twoj) * (np.linalg.det(g) ** ((m - twoj) // 2))

def get_irreps():
    B3, Pi3, S3 = site_data(3)
    B2, Pi2, S2 = site_data(2)
    site = []
    for W, mult in irreps(B3, rng):
        site.append(dict(m=W.shape[1], pi=W.T @ Pi3 @ W, I=np.eye(W.shape[1]), s=W.T @ S3 @ W))
    log = []
    for W, mult in irreps(B2, rng):
        log.append(dict(m=W.shape[1], P=W.T @ Pi2 @ W, I=np.eye(W.shape[1]), s=W.T @ S2 @ W))
    site.sort(key=lambda d: (-d['m'], -np.trace(d['s'])))
    big = site[0]; ones = site[1:]
    assert big['m'] == 2 and all(o['m'] == 1 and abs(o['pi'][0, 0]) < 1e-12 for o in ones)
    return big, ones, log

def build_blocks(n, NF=None):
    big, ones, log = get_irreps()
    q2 = big['I'] - big['pi']; p2 = big['pi']; s2 = big['s']
    sa = ones[0]['s'][0, 0]; sb = ones[1]['s'][0, 0]
    NF = NF or (n + 1)
    ts = np.exp(2j * np.pi * np.arange(NF) / NF)
    blocks = []
    for n2 in range(n + 1):
        for na in range(n - n2 + 1):
            nb = n - n2 - na
            sgn = (sa ** na) * (sb ** nb)
            for twoj in range(n2, -1, -2):
                Dvals = [Dj(q2 + t * p2, n2, twoj) for t in ts]
                coef = np.fft.fft(np.array(Dvals), axis=0) / NF   # coef[k] = sum_r D(t_r) t_r^{-k}/NF
                # careful: fft uses exp(-2 pi i k r/NF) -> coefficient of t^k
                Ds = Dj(s2, n2, twoj).real
                for mu in log:
                    Sblk = sgn * np.kron(mu['s'], Ds)
                    w, v = np.linalg.eigh((Sblk + Sblk.T) / 2)
                    V = v[:, w > 0.5]
                    if V.shape[1] == 0:
                        continue
                    Y = {}
                    for nu, opL in (('P', mu['P']), ('Q', mu['I'] - mu['P'])):
                        for k in range(n + 1):
                            M = np.kron(opL, coef[k].real)
                            Y[(nu, k)] = V.T @ M @ V
                    blocks.append(dict(n2=n2, na=na, nb=nb, twoj=twoj, mu=mu['m'], V=V, Y=Y))
    return blocks

def kraw(n):
    """K[j,k] = sum_{|T|=k} 4^{|T cap J|} (-2)^{|T \\ J|} / C(n,k) for |J| = j."""
    K = np.zeros((n + 1, n + 1))
    for j in range(n + 1):
        for k in range(n + 1):
            K[j, k] = sum(comb(j, i) * comb(n - j, k - i) * 4.0 ** i * (-2.0) ** (k - i)
                          for i in range(max(0, k - n + j), min(j, k) + 1)) / comb(n, k)
    return K

def level1_cons(A, Cq, n):
    """swap-sign vertex tests on symmetric data (A_k, Cq_k); a_T = A_k/C(n,k), b_T = Cq_k/(3C(n,k))."""
    K = kraw(n)
    cons = []
    for j in range(n + 1):
        sc = np.abs(K[j]).max()
        At = (K[j] / sc) @ A
        Bt = (K[j] / sc) @ Cq / 3
        cons += [At + Bt >= 0, 3 * Bt - At >= 0]
    return cons

def solve(n, mode, level=2, target=None, M=None, sigma=None, ppt1=True, verbose=False, solver='CLARABEL'):
    """mode: 'feas' (target=(A,Cq)), 'law' (target=A only), 'maxP1' (slice M), 'minr' (slice M, sigma)."""
    A = cp.Variable(n + 1); Cq = cp.Variable(n + 1)
    cons = [A >= 0, Cq >= 0, cp.sum(A) == 1, cp.sum(Cq) == 3]
    if level >= 2:
        blocks = build_blocks(n)
        cA = 0; cQ = 0
        exprA = [0] * (n + 1); exprQ = [0] * (n + 1)
        for b in blocks:
            d = b['V'].shape[1]
            Z = cp.Variable((d, d), PSD=True)
            b['Z'] = Z
            for k in range(n + 1):
                exprA[k] = exprA[k] + cp.trace(Z @ b['Y'][('P', k)])
                exprQ[k] = exprQ[k] + cp.trace(Z @ b['Y'][('Q', k)])
        cons += [A[k] == exprA[k] for k in range(n + 1)]
        cons += [Cq[k] == exprQ[k] for k in range(n + 1)]
    if ppt1:
        cons += level1_cons(A, Cq, n)
    if M is not None:
        cons += [A[k] == 0 for k in range(M + 1, n + 1)]
    if mode == 'feas':
        cons += [A == target[0], Cq == target[1]]
        obj = cp.Minimize(0)
    elif mode == 'law':
        cons += [A == target]
        obj = cp.Minimize(0)
    elif mode == 'maxP1':
        obj = cp.Maximize(A[1])
    elif mode == 'minr':
        obj = cp.Minimize(sum((-sigma) ** k * A[k] for k in range(n + 1)))
    prob = cp.Problem(obj, cons)
    prob.solve(solver=solver, verbose=verbose)
    return prob.status, prob.value, (A.value, Cq.value)

def robust_feas(n, A0, Cq0, level=2, ppt1=True, lawonly=False, solver='CLARABEL'):
    """distance-type test: max lambda s.t. (1-lambda)*target + lambda*(product reference) ... instead we
    minimise ||(A,Cq) - target||_1 over the relaxation."""
    A = cp.Variable(n + 1); Cq = cp.Variable(n + 1)
    cons = [A >= 0, Cq >= 0, cp.sum(A) == 1, cp.sum(Cq) == 3]
    if level >= 2:
        blocks = build_blocks(n)
        exprA = [0] * (n + 1); exprQ = [0] * (n + 1)
        for b in blocks:
            d = b['V'].shape[1]
            Z = cp.Variable((d, d), PSD=True)
            for k in range(n + 1):
                exprA[k] = exprA[k] + cp.trace(Z @ b['Y'][('P', k)])
                exprQ[k] = exprQ[k] + cp.trace(Z @ b['Y'][('Q', k)])
        cons += [A[k] == exprA[k] for k in range(n + 1)]
        cons += [Cq[k] == exprQ[k] for k in range(n + 1)]
    if ppt1:
        cons += level1_cons(A, Cq, n)
    dist = cp.norm1(A - A0) + (0 if lawonly else cp.norm1(Cq - Cq0) / 3)
    prob = cp.Problem(cp.Minimize(dist), cons)
    prob.solve(solver=solver)
    return prob.status, prob.value
