"""Agent H: search for violated EP_{n-1} localizers  E_L[q_{n-1}(K C L^dag) |h|^2] < 0  at a pseudo-moment L.
C = P_z - P_zbar (sign=-1) or P_z + P_zbar (sign=+1);  K C L^dag = (Kz)(Lz)^dag + sign (K zbar)(L zbar)^dag.
K, L, h product maps (old sites 3x3, last site a row).  Alternating minimisation: the value is a Hermitian form
in each block (one per-site map), computed by polarisation."""
import numpy as np, itertools
from genloc import Factor, q_localizer


class Params:
    def __init__(self, nold, rng):
        cr = lambda *s: rng.standard_normal(s) + 1j * rng.standard_normal(s)
        self.blocks = {}
        for nm in ('K', 'L', 'H'):
            for s in range(nold):
                self.blocks[(nm, s)] = cr(3, 3)
            self.blocks[(nm, 'r')] = cr(3)
        self.nold = nold
        self.normalize()

    def normalize(self):
        for k in self.blocks:
            self.blocks[k] = self.blocks[k] / np.linalg.norm(self.blocks[k])

    def factors(self):
        F = {}
        for nm in ('K', 'L', 'H'):
            F[nm] = ([self.blocks[(nm, s)] for s in range(self.nold)], self.blocks[(nm, 'r')])
        return F


def value(Lf, P, sign, use_mult=True):
    F = P.factors()
    K = Factor(*F['K']); L = Factor(*F['L'])
    Kb = Factor(*F['K'], conj=True); Lb = Factor(*F['L'], conj=True)
    H = Factor(*F['H']) if use_mult else None
    terms = [(1.0, K, L), (float(sign), Kb, Lb)]
    return np.real(q_localizer(Lf, terms, H))


def block_form(Lf, P, key, sign, use_mult=True):
    shp = P.blocks[key].shape
    d = int(np.prod(shp))
    E = np.eye(d)
    old = P.blocks[key].copy()

    def f(v):
        P.blocks[key] = v.reshape(shp)
        return value(Lf, P, sign, use_mult)
    diag = np.array([f(E[i]) for i in range(d)])
    M = np.diag(diag).astype(complex)
    for i in range(d):
        for j in range(i + 1, d):
            a = f(E[i] + E[j]); b = f(E[i] + 1j * E[j])
            re = (a - diag[i] - diag[j]) / 2
            im = (b - diag[i] - diag[j]) / 2
            # f(e_i + i e_j) = M_ii + M_jj - 2 Im M_ij
            M[i, j] = re - 1j * im
            M[j, i] = np.conj(M[i, j])
    P.blocks[key] = old
    return M


def search(Lf, nold, sign, rng, sweeps=6, use_mult=True, verbose=True):
    P = Params(nold, rng)
    keys = list(P.blocks.keys())
    if not use_mult:
        keys = [k for k in keys if k[0] != 'H']
    hist = []
    for sw in range(sweeps):
        for key in keys:
            M = block_form(Lf, P, key, sign, use_mult)
            w, V = np.linalg.eigh(M)
            P.blocks[key] = V[:, 0].reshape(P.blocks[key].shape)
        v = value(Lf, P, sign, use_mult)
        hist.append(v)
        if verbose:
            print('  sweep %d  value %.4e' % (sw, v), flush=True)
    return v, P
