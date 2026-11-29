"""Which degree-6 constraint excludes agent D's exact n = 4 pseudo-enumerator?

D's witness is a vector of S_n-symmetric two-replica sector weights e_tau = <zz|E_tau|zz>.  It determines every
degree-(2,2) invariant m(O) = <zz|(x)O_s|zz>, O_s in {I, F, D} (all three matchings of a0 a1 b0 b1), through
I = E0+E1+E2, F = E0-E1+E2, D = 3 E0.  In the three-replica relaxation the degree-4 moment of a 4-slot tuple t is the
degree-6 moment of t + (a2 b2) (|z| = 1).  We pin those and test feasibility, block by block.
"""
import numpy as np, itertools, sys
from fractions import Fraction as Fr
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
import rep3
from rep3 import MIDX, Relax, solve
from sector_lp import comps, mult
import cvxpy as cp

n = int(sys.argv[1]) if len(sys.argv) > 1 else 4


def witness(n):
    import contextlib, io
    with contextlib.redirect_stdout(io.StringIO()):
        import exact_cert
    C, p, ok, Q = exact_cert.exact_vertex(n)
    _, RN = exact_cert.sym_exact(exact_cert.Nq, n)
    e = exact_cert.matvec(RN, p)
    return C, p, e, Q


C, p, e, Qw = witness(n)
cidx = {c: i for i, c in enumerate(C)}
print('witness Q =', Qw)
# per-sector e value (D's e_c is per sector, composition-symmetric)
coef = {'I': (1, 1, 1), 'F': (1, -1, 1), 'D': (3, 0, 0)}
slot4 = {'I': ((0, 3), (1, 4), (2, 5)), 'F': ((0, 4), (1, 3), (2, 5)), 'D': ((0, 1), (2, 5), (3, 4))}


def m_of(O):
    tot = Fr(0)
    for tau in itertools.product(range(3), repeat=n):
        w = 1
        for s in range(n):
            w *= coef[O[s]][tau[s]]
        if w:
            c = (tau.count(0), tau.count(1), tau.count(2))
            tot += w * e[cidx[c]]
    return tot


R = Relax(n)
pins = {}
for O in itertools.product('IFD', repeat=n):
    o = R.orbit_of([MIDX[tuple(sorted(slot4[x]))] for x in O])
    v = m_of(O)
    if o in pins:
        assert pins[o] == v, ('inconsistent', O)
    pins[o] = v
print('%d degree-4 orbit values pinned; Q from pins = %s' % (len(pins), sum(R.obj[o] * float(v) for o, v in pins.items())))


def feas(blocks_filter, name):
    keep = [bl for bl in R.blocks if blocks_filter(bl)]
    saved = R.blocks
    R.blocks = keep
    t = cp.Variable()
    # maximise the smallest eigenvalue margin t over all kept blocks with the witness pinned
    import scipy.sparse as sp
    x = cp.Variable(R.norb)
    cons = [x[R.norm_orb] == 1, x[R.zero_orbits] == 0]
    cons += [x[o] == float(v) for o, v in pins.items()]
    for (b, lam, size, pairs, rows) in R.blocks:
        vals = rows @ x
        ri = [a * size + c for (a, c) in pairs] + [c * size + a for (a, c) in pairs]
        ci = list(range(len(pairs))) * 2
        S = sp.csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(size * size, len(pairs)))
        S.sum_duplicates(); S.data[:] = 1.0
        M = cp.reshape(S @ vals, (size, size), order='C')
        cons.append(0.5 * (M + M.T) - t * np.eye(size) >> 0)
    cons.append(t <= 1)
    prob = cp.Problem(cp.Maximize(t), cons)
    prob.solve(solver='CLARABEL')
    R.blocks = saved
    print('%-40s best min-eigenvalue margin = %.4e (%s)' % (name, prob.value, prob.status))
    return prob.value


feas(lambda bl: True, 'all degree-6 blocks')
feas(lambda bl: bl[0] == 'zzz', 'charge-3 block zzz only')
feas(lambda bl: bl[0] == 'zzzb', 'charge-1 block zz zbar only')
for lam in sorted(set(bl[1] for bl in R.blocks)):
    for b in ['zzz', 'zzzb']:
        v = feas(lambda bl, lam=lam, b=b: bl[1] == lam and bl[0] == b, '%s %s' % (b, lam))
