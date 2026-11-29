"""Agent H: general product-structured localizers E_L[ q_{n-1}(C'(z)) |h(z)|^2 ] for the 3-replica relaxation.

C'(z) = sum_t s_t a_t(z) b_t(z)^dagger on (C^3)^{(x)(n-1)}, where every vector-valued factor is
f(z) = (M_1 (x) ... (x) M_{n-1} (x) r) w,  w = z or zbar,   M_s 3x3, r a 1x3 row (slice of site n).
(The sliced site is the last one.)  h(z) = (eta_1 (x) ... (x) eta_n) z, a product functional, or 'trace'
multiplier sum_basis (the ||(I (x) <u|) z||^2 type, eta_s = identity on old sites).
Every term is a product over sites of 6-slot tensors; each is replaced by its O(3) twirl (Weingarten),
then contracted with the full moment tensor L[m_1..m_n].
"""
import numpy as np, itertools
from loc3 import Relax, MATCH, NM, GINV

# 0/1 matrix: Mmat[m, idx] = 1 if 6-index idx respects matching m
_IDX = np.array(list(itertools.product(range(3), repeat=6)))
MMAT = np.zeros((NM, 729))
for m in range(NM):
    ok = np.ones(729, bool)
    for (p, q) in MATCH[m]:
        ok &= _IDX[:, p] == _IDX[:, q]
    MMAT[m, ok] = 1


def beta_tensor(T):
    """T: 3^6 complex tensor in slot order (a0 a1 a2 b0 b1 b2). returns twirl coefficients (15,)."""
    return GINV @ (MMAT @ T.reshape(-1))


def full_L(R, x):
    return np.asarray(x)[R.orb_of_slot_tuple].reshape([NM] * R.n)


def contract(Lf, betas):
    """sum over m_1..m_n prod_s betas[s][m_s] L[m]."""
    T = Lf.astype(complex)
    for b in betas:
        T = np.tensordot(b, T, axes=([0], [0]))
    return T


class Factor:
    """vector-valued linear image of z (conj=False) or zbar (conj=True): per-old-site 3x3 maps, last-site row."""

    def __init__(self, mats, row, conj=False):
        self.mats = [np.asarray(M, complex) for M in mats]
        self.row = None if row is None else np.asarray(row, complex)
        self.conj = conj

    def bar(self):
        return Factor([M.conj() for M in self.mats], None if self.row is None else self.row.conj(), not self.conj)


def term_site_tensors(fs, pairing_old, mult):
    """fs: list of 4 Factors [p0,p1,p2,p3] (already conjugated as they appear in the scalar);
    pairing_old[s]: list of 2 pairs of positions in 0..3 contracted at old site s;
    mult: (hz, hzb) pair of Factors for the multiplier slots, or None.
    Returns the per-site 6-slot tensors (n of them) after assigning z-factors to a-slots, zbar to b-slots."""
    allf = list(fs) + ([mult[0], mult[1]] if mult is not None else [])
    zpos = [i for i, f in enumerate(allf) if not f.conj]
    bpos = [i for i, f in enumerate(allf) if f.conj]
    if len(zpos) != 3 or len(bpos) != 3:
        return None
    order = zpos + bpos  # slot k  <- factor order[k]
    nold = len(fs[0].mats)
    tens = []
    letters = 'abcdef'
    for s in range(nold):
        # T[alpha_f ...] = sum_out prod_f M_f[out_f, alpha_f] * pairings
        mats = [f.mats[s] for f in allf]
        # build einsum: output indices o0..o5, input indices i0..i5
        outs = ['o%d' % k for k in range(len(allf))]
        # pairing: identify outputs
        lab = {}
        nxt = iter('pqrstuvw')
        for (p, q) in pairing_old[s]:
            c = next(nxt); lab[p] = c; lab[q] = c
        if mult is not None:
            c = next(nxt); lab[4] = c; lab[5] = c
        ins = 'ABCDEF'[:len(allf)]
        expr = ','.join(lab[k] + ins[k] for k in range(len(allf))) + '->' + ''.join(ins[order[k]] for k in range(6))
        tens.append(np.einsum(expr, *mats))
    if allf[0].row is not None:
        rows = [f.row for f in allf]
        T = np.einsum('A,B,C,D,E,F->ABCDEF', *[rows[order[k]] for k in range(6)])
        tens.append(T)
    return tens


def q_localizer(Lf, C_terms, mult=None):
    """E_L[ q_{n-1}(C') * |h|^2 ] with C' = sum_t s_t a_t b_t^dagger, C_terms = [(s_t, a_t, b_t)].
    mult = (hz Factor) or None (then no multiplier; only valid if the degree is made up elsewhere)."""
    nold = len(C_terms[0][1].mats)
    total = 0.0
    hpair = None if mult is None else (mult, mult.bar())
    for r in range(nold + 1):
        for J in itertools.combinations(range(nold), r):
            cfJ = (-0.5) ** r
            for (s1, a1, b1) in C_terms:       # Y = Tr_J a1 b1^dag
                for (s2, a2, b2) in C_terms:   # X = Tr_J a2 b2^dag ; <X,Y> = Tr X^dag Y
                    # scalar: sum conj(X) Y; X_{rr'} = sum_j a2_{j r} conj(b2_{j r'}) ...
                    # factors in conj(X)Y: abar2, b2, a1, bbar1   positions 0..3
                    fs = [a2.bar(), b2, a1, b1.bar()]
                    # Y_{r r'} = sum_{j in J} a1_{j r} bbar1_{j r'}; conj(X)_{rr'} = sum abar2_{j r} b2_{j r'}
                    # at s in J: a1-bbar1 and abar2-b2 contracted ; s not in J: a1-abar2 (row), bbar1-b2 (col)
                    pairing = [[(2, 3), (0, 1)] if s in J else [(2, 0), (3, 1)] for s in range(nold)]
                    tens = term_site_tensors(fs, pairing, hpair)
                    if tens is None:
                        continue
                    betas = [beta_tensor(T) for T in tens]
                    total += cfJ * np.conj(s2) * s1 * contract(Lf, betas)
    return total


def q_localizer_row(R, C_terms, mult_pair):
    """linear functional (complex, norb) of E[q(C') h1(z) conj(h2(z))], mult_pair = (h1 Factor on z, h2bar Factor on zbar)."""
    nold = len(C_terms[0][1].mats)
    out = np.zeros(R.norb, complex)
    acc = np.zeros(NM ** R.n, complex)
    for r in range(nold + 1):
        for J in itertools.combinations(range(nold), r):
            cfJ = (-0.5) ** r
            for (s1, a1, b1) in C_terms:
                for (s2, a2, b2) in C_terms:
                    fs = [a2.bar(), b2, a1, b1.bar()]
                    pairing = [[(2, 3), (0, 1)] if s in J else [(2, 0), (3, 1)] for s in range(nold)]
                    tens = term_site_tensors(fs, pairing, mult_pair)
                    if tens is None:
                        continue
                    P = np.ones(1, complex)
                    for T in tens:
                        P = np.kron(P, beta_tensor(T))
                    acc += cfJ * np.conj(s2) * s1 * P
    np.add.at(out, R.orb_of_slot_tuple, acc)
    return out
