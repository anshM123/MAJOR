"""Agent H: cutting planes for the two-replica LP from EP_{n-1}:  E[q_{n-1}(a1 b1^dag + a2 b2^dag)] >= 0,
a_t, b_t product-structured linear images of z or zbar (charge pattern given), last site sliced.
Alternating minimisation over stacked per-site blocks (each a Hermitian form), then add the cut and re-solve."""
import numpy as np, sys, itertools, time
from rep2 import Relax2, F2, q_loc_value, q_loc_row, solve_lp


class CP:
    def __init__(self, nold, conj, rng):
        # conj = (ca1, cb1, ca2, cb2): whether the factor acts on zbar
        cr = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
        self.nold = nold; self.conj = conj
        # blocks: ('a', s) -> (2,3,3) stacked maps of a1,a2 at site s ; ('a','r') -> (2,3)
        self.B = {}
        for side in 'ab':
            for s in range(nold):
                self.B[(side, s)] = cr(2, 3, 3)
            self.B[(side, 'r')] = cr(2, 3)
        for k in self.B:
            self.B[k] /= np.linalg.norm(self.B[k])

    def terms(self):
        mk = lambda side, t, c: F2([self.B[(side, s)][t] for s in range(self.nold)], self.B[(side, 'r')][t], conj=c)
        ca1, cb1, ca2, cb2 = self.conj
        return [(1.0, mk('a', 0, ca1), mk('b', 0, cb1)), (1.0, mk('a', 1, ca2), mk('b', 1, cb2))]


def val(Lf, P):
    return np.real(q_loc_value(Lf, P.terms()))


def block_form(Lf, P, key):
    shp = P.B[key].shape; d = int(np.prod(shp)); E = np.eye(d); old = P.B[key].copy()

    def f(v):
        P.B[key] = v.reshape(shp); return val(Lf, P)
    dg = np.array([f(E[i]) for i in range(d)])
    M = np.diag(dg).astype(complex)
    for i in range(d):
        for j in range(i + 1, d):
            a = f(E[i] + E[j]); b = f(E[i] + 1j * E[j])
            M[i, j] = (a - dg[i] - dg[j]) / 2 - 1j * (b - dg[i] - dg[j]) / 2
            M[j, i] = np.conj(M[i, j])
    P.B[key] = old
    return M


def search(Lf, nold, conj, rng, sweeps=8, tol=1e-10):
    P = CP(nold, conj, rng)
    last = None
    for sw in range(sweeps):
        for key in list(P.B.keys()):
            M = block_form(Lf, P, key)
            w, V = np.linalg.eigh(M)
            P.B[key] = V[:, 0].reshape(P.B[key].shape)
        v = val(Lf, P)
        if last is not None and abs(v - last) < tol:
            break
        last = v
    return v, P


if __name__ == '__main__':
    n = int(sys.argv[1]); fam = sys.argv[2]   # fam: 'c0' (z zbar), 'c2' (zz), 'all'
    R = Relax2(n)
    rng = np.random.default_rng(int(sys.argv[3]) if len(sys.argv) > 3 else 0)
    pats = {'c2': [(False, True, False, True)],
            'c0': [(False, False, False, False), (False, False, True, True)],
            'all': [(False, True, False, True), (False, False, False, False), (False, False, True, True)]}[fam]
    cuts = []
    res = solve_lp(R)
    print('n=%d base LP %.6f' % (n, res.fun), flush=True)
    for it in range(40):
        Lf = R.full(res.x)
        best = None
        for conj in pats:
            for trial in range(4):
                v, P = search(Lf, n - 1, conj, rng)
                if best is None or v < best[0]:
                    best = (v, P, conj)
        print(' it %d: most violated cut %.3e (pattern %s)' % (it, best[0], best[2]), flush=True)
        if best[0] > -1e-9:
            break
        row = q_loc_row(R, best[1].terms())
        cuts.append(row / np.abs(row).max())
        res = solve_lp(R, extra=cuts)
        print('   LP with %d cuts: %.6f' % (len(cuts), res.fun), flush=True)
    np.save('cut2_n%d_%s.npy' % (n, fam), np.array(cuts))
