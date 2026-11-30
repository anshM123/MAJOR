"""Per-site data for the Clifford-symmetrised Gram SDP (qutrit Weyl operators).

Labels a = (p, q) in F_3^2, index 3p + q.  D_a = w^{2pq} X^p Z^q (symmetric Weyl operators, w = e^{2 pi i/3}).
Pair types of (a, b) under SL(2,3) (exact orbits, checked below):
  0: (0,0)   1: (0,b)   2: (a,0)   3: (a,a)   4: (a,2a)   5: (a,b) <a,b> = 1   6: (a,b) <a,b> = 2
with <a,b> = p_a q_b - q_a p_b (mod 3).
"""
import itertools
import numpy as np

W = np.exp(2j * np.pi / 3)
LAB = [(p, q) for p in range(3) for q in range(3)]


def X1():
    M = np.zeros((3, 3), complex)
    for j in range(3):
        M[(j + 1) % 3, j] = 1
    return M


def Z1():
    return np.diag([W ** j for j in range(3)])


def D(a):
    p, q = a
    return W ** (2 * p * q % 3) * np.linalg.matrix_power(X1(), p) @ np.linalg.matrix_power(Z1(), q)


DM = [D(a) for a in LAB]


def idx(a):
    return 3 * (a[0] % 3) + (a[1] % 3)


def add(a, b):
    return ((a[0] + b[0]) % 3, (a[1] + b[1]) % 3)


def neg(a):
    return ((-a[0]) % 3, (-a[1]) % 3)


def symp(a, b):
    return (a[0] * b[1] - a[1] * b[0]) % 3


def ptype(a, b):
    z = (0, 0)
    if a == z and b == z:
        return 0
    if a == z:
        return 1
    if b == z:
        return 2
    if a == b:
        return 3
    if b == ((2 * a[0]) % 3, (2 * a[1]) % 3):
        return 4
    return 5 if symp(a, b) == 1 else 6


NT = 7
TYPE = np.array([[ptype(a, b) for b in LAB] for a in LAB])
TSIZE = np.array([(TYPE == t).sum() for t in range(NT)])  # 1, 8, 8, 8, 8, 24, 24
DIAG_TYPES = (0, 3)
TRANSPOSE = [0, 2, 1, 3, 4, 6, 5]


def coef(Mat, a):
    """c with Mat = c D_a (Mat assumed proportional to D_a)."""
    return np.trace(DM[idx(a)].conj().T @ Mat) / 3


def check_orbits():
    """Orbits of SL(2,3) on pairs coincide with the 7 types; Clifford unitaries exist with U D_a U^* = D_{Sa}."""
    gens = [np.array([[0, 2], [1, 0]]), np.array([[1, 0], [1, 1]])]
    G = {(1, 0, 0, 1)}
    frontier = [np.eye(2, dtype=int)]
    while frontier:
        new = []
        for g in frontier:
            for h in gens:
                m = (h @ g) % 3
                key = tuple(m.flatten())
                if key not in G:
                    G.add(key)
                    new.append(m)
        frontier = new
    assert len(G) == 24
    act = lambda m, a: ((m[0][0] * a[0] + m[0][1] * a[1]) % 3, (m[1][0] * a[0] + m[1][1] * a[1]) % 3)
    seen = set(); orbits = []
    for a in LAB:
        for b in LAB:
            if (a, b) in seen:
                continue
            orb = set()
            for key in G:
                m = np.array(key).reshape(2, 2)
                orb.add((act(m, a), act(m, b)))
            seen |= orb
            orbits.append(orb)
    assert len(orbits) == 7
    for orb in orbits:
        assert len({ptype(a, b) for a, b in orb}) == 1
    # Clifford unitaries for generators: solve U D_a = D_{Sa} U
    for h in gens:
        rows = []
        for a in LAB:
            A = DM[idx(a)]; B = DM[idx(act(h, a))]
            rows.append(np.kron(np.eye(3), A.T) - np.kron(B, np.eye(3)))  # vec(U A - B U), row-major vec
        Mbig = np.vstack(rows)
        _, s, vh = np.linalg.svd(Mbig)
        assert s[-1] < 1e-10 and s[-2] > 1e-6
        U = vh[-1].conj().reshape(3, 3)
        U = U / np.sqrt(abs(np.trace(U @ U.conj().T)) / 3)
        assert np.allclose(U @ U.conj().T, np.eye(3))
        for a in LAB:
            assert np.allclose(U @ DM[idx(a)] @ U.conj().T, DM[idx(act(h, a))])
    return True


def kernel_G():
    """G_{a,b} = 3^{-N} sum_c alpha(a,c) beta(b,c) H_{a-c, b-c};  D_a^* D_c = alpha D_{c-a}, D_b D_c^* = beta D_{b-c},
    and Tr(Pi D_{c-a}) = conj Tr(Pi D_{a-c}).  Returns 7x7 kernel K[t, t'] (checked rep-independent)."""
    K = np.zeros((NT, NT), complex)
    done = [False] * NT
    for a in LAB:
        for b in LAB:
            t = TYPE[idx(a), idx(b)]
            row = np.zeros(NT, complex)
            for c in LAB:
                al = coef(DM[idx(a)].conj().T @ DM[idx(c)], add(c, neg(a)))
                be = coef(DM[idx(b)] @ DM[idx(c)].conj().T, add(b, neg(c)))
                row[TYPE[idx(add(a, neg(c))), idx(add(b, neg(c)))]] += al * be
            if not done[t]:
                K[t] = row; done[t] = True
            else:
                assert np.allclose(K[t], row)
    return K


def kernel_P():
    """Projector row: f_a = Tr(Pi Pi D_a) = 3^{-N} sum_c f_c beta'(a,c) f_{a-c}, D_a D_c^* = beta' D_{a-c};
    f_{a-c} = conj f_{c-a}, so f_a = 3^{-N} sum_c beta' H_{c-a, c}.  Kernel rows for a_nu = 0 and a_nu != 0."""
    K = np.zeros((2, NT), complex)
    done = [False, False]
    for a in LAB:
        s = 0 if a == (0, 0) else 1
        row = np.zeros(NT, complex)
        for c in LAB:
            bp = coef(DM[idx(a)] @ DM[idx(c)].conj().T, add(a, neg(c)))
            row[TYPE[idx(add(c, neg(a))), idx(c)]] += bp
        if not done[s]:
            K[s] = row; done[s] = True
        else:
            assert np.allclose(K[s], row)
    return K


def type_matrices():
    E = np.zeros((NT, 9, 9))
    for i in range(9):
        for j in range(9):
            E[TYPE[i, j], i, j] = 1
    return E


def block_structure():
    """Block-diagonalise the 7-dim algebra span{E_t}: returns (XT, s) with XT[t] the 2x2 image on the trivial
    isotypic space (orthonormal basis e_0, u) and s[i][t] the scalar on the i-th nontrivial isotypic component."""
    E = type_matrices()
    rng = np.random.default_rng(0)
    # centre: Z commuting with all E_t, Z in algebra
    basis = E.reshape(NT, 81).T  # 81 x 7
    rows = []
    for t in range(NT):
        cols = []
        for t2 in range(NT):
            cols.append((E[t2] @ E[t] - E[t] @ E[t2]).flatten())
        rows.append(np.array(cols).T)
    Mc = np.vstack(rows)
    _, s, vh = np.linalg.svd(Mc)
    nullity = (s < 1e-9).sum() + (NT - len(s))
    cen = vh[-nullity:]
    Zc = sum((rng.standard_normal() + 1j * rng.standard_normal()) * (c @ E.reshape(NT, 81)).reshape(9, 9)
             for c in cen)
    ev, vec = np.linalg.eig(Zc)  # Zc is normal (centre of a *-algebra)
    # group eigenvalues
    groups = []
    for i, e in enumerate(ev):
        for g in groups:
            if abs(ev[g[0]] - e) < 1e-7:
                g.append(i); break
        else:
            groups.append([i])
    triv = np.zeros((9, 2)); triv[0, 0] = 1; triv[1:, 1] = 1 / np.sqrt(8)
    XT = np.array([triv.T @ E[t] @ triv for t in range(NT)])
    scal = []
    for g in groups:
        V, _ = np.linalg.qr(vec[:, g])
        if np.linalg.norm(triv.T @ V) > 1e-6:
            assert np.linalg.norm(V @ V.conj().T - triv @ triv.T) < 1e-8
            continue
        P = V @ V.conj().T
        sc = []
        for t in range(NT):
            M = E[t] @ P
            lam = np.trace(M) / len(g)
            assert np.allclose(M, lam * P, atol=1e-9)
            sc.append(lam)
        scal.append((len(g), np.array(sc)))
    return XT, scal


if __name__ == '__main__':
    print('orbits / Clifford:', check_orbits())
    print('type sizes', TSIZE)
    KG = kernel_G(); KP = kernel_P()
    np.set_printoptions(precision=4, suppress=True, linewidth=150)
    print('K_G =\n', KG)
    print('K_P =\n', KP)
    XT, scal = block_structure()
    print('XT =\n', XT)
    for d, s in scal:
        print('irrep dim', d, 'scalars', s)
