"""n = 4 three-replica SDP: dual certificate structure and ablations.
Dual identity (in the 89 orbit variables):  obj = kappa*e_norm + sum_zero mu_o e_o + sum_blocks A_b^*(Y_b),  Y_b >= 0.
Reports kappa (the certified lower bound), the identity residual, and which blocks carry dual weight.
Ablations: drop the charge-3 block / the charge-1 block / keep only some lambda-types."""
import numpy as np, sys, itertools
import cvxpy as cp
import scipy.sparse as sp
from rep3 import Relax

n = int(sys.argv[1]) if len(sys.argv) > 1 else 4
R = Relax(n)


def run(keep, label, pins=None):
    x = cp.Variable(R.norb)
    cons = [x[R.norm_orb] == 1, x[R.zero_orbits] == 0]
    if pins:
        cons += [x[o] == v for o, v in pins.items()]
    psd = []
    for bl in R.blocks:
        if not keep(bl):
            continue
        b, lam, size, pairs, rows = bl
        ri = [a * size + c for (a, c) in pairs] + [c * size + a for (a, c) in pairs]
        ci = list(range(len(pairs))) * 2
        S = sp.csr_matrix((np.ones(len(ri)), (ri, ci)), shape=(size * size, len(pairs)))
        S.sum_duplicates(); S.data[:] = 1.0
        M = cp.reshape(S @ (rows @ x), (size, size), order='C')
        c = (0.5 * (M + M.T) >> 0)
        cons.append(c); psd.append((bl, c))
    prob = cp.Problem(cp.Minimize(R.obj @ x), cons)
    try:
        prob.solve(solver='CLARABEL')
    except Exception as ex:
        print('%-45s solver failure %s' % (label, ex)); return None
    print('%-45s min Q = %.6e  (%s)' % (label, prob.value, prob.status))
    return prob, x, psd, cons


if __name__ == '__main__':
    out = run(lambda bl: True, 'all blocks')
    prob, x, psd, cons = out
    kappa = cons[0].dual_value
    print('  kappa (dual of normalisation) =', kappa)
    wts = []
    for (bl, c) in psd:
        Y = c.dual_value
        ev = np.linalg.eigvalsh(0.5 * (Y + Y.T))
        wts.append((np.trace(Y), bl[0], bl[1], bl[2], ev.min(), (ev > 1e-6 * max(1, ev.max())).sum()))
    wts.sort(reverse=True)
    print('  blocks with dual weight (trace, block, lambda, size, min eig, rank):')
    for w in wts:
        if w[0] > 1e-7:
            print('   %.3e %-5s %s size %d mineig %.1e rank %d' % w)
    run(lambda bl: bl[0] == 'zzz', 'charge-3 block (z z z) only')
    run(lambda bl: bl[0] == 'zzzb', 'charge-1 block (z z zbar) only')
