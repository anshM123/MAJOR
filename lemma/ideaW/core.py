"""Independent implementation of q, r and the adapted compression map (ideaW)."""
import itertools
import numpy as np

_cache = {}


def setup(k):
    if k in _cache:
        return _cache[k]
    subsets = []
    for m in range(k + 1):
        for J in itertools.combinations(range(k), m):
            subsets.append(J)
    rows = list(range(k))
    cols = list(range(k, 2 * k))
    info = []
    for J in subsets:
        # partial trace over J: set col index of copy j equal to row index
        ins = rows + [cols[i] if i not in J else rows[i] for i in range(k)]
        outs = [rows[i] for i in range(k) if i not in J] + [cols[i] for i in range(k) if i not in J]
        w = (-0.5) ** len(J)
        info.append((J, ins, outs, w))
    # reduced-operator index lists for each copy i: trace all other copies of a PSD matrix
    red = []
    for i in range(k):
        ins = rows + [cols[j] if j == i else rows[j] for j in range(k)]
        outs = [rows[i], cols[i]]
        red.append((ins, outs))
    _cache[k] = (info, red)
    return _cache[k]


def ptrace(Ct, ins, outs):
    return np.einsum(Ct, ins, outs)


def q_val(C, k):
    info, _ = setup(k)
    Ct = C.reshape((3,) * (2 * k))
    q = 0.0
    for J, ins, outs, w in info:
        T = np.einsum(Ct, ins, outs)
        q += w * np.vdot(T, T).real
    return q


def q_and_grad(C, k):
    """q and G = dq/d conj(C) (so the real gradient wrt Re,Im is 2G)."""
    info, _ = setup(k)
    Ct = C.reshape((3,) * (2 * k))
    q = 0.0
    G = np.zeros_like(Ct)
    eye = np.eye(3)
    for J, ins, outs, w in info:
        T = np.einsum(Ct, ins, outs)
        q += w * np.vdot(T, T).real
        if len(J) == 0:
            G += w * T
        else:
            args = [T, outs]
            for j in J:
                args += [eye, [j, k + j]]
            G += w * np.einsum(*args, list(range(2 * k)))
    return q, G.reshape(C.shape)


def r_val(C, k):
    n2 = np.vdot(C, C).real
    return q_val(C, k) / n2


def proj(F):
    Qm, _ = np.linalg.qr(F)
    return Qm @ Qm.conj().T


def reduced(P, k, i):
    _, red = setup(k)
    ins, outs = red[i]
    return np.einsum(P.reshape((3,) * (2 * k)), ins, outs)


def top2proj(rho):
    w, V = np.linalg.eigh(rho)
    V2 = V[:, 1:]
    return V2 @ V2.conj().T, w


def embed(M, k, i):
    return np.kron(np.kron(np.eye(3 ** i), M), np.eye(3 ** (k - 1 - i)))


def compressions(F, A, k):
    """Return list of C_i and the eigenvalue arrays of rho_i (range) and sigma_i (co-range)."""
    C = F @ A.conj().T
    PF = proj(F)
    PA = proj(A)
    out = []
    eigs = []
    for i in range(k):
        P, wr = top2proj(reduced(PF, k, i))
        Q, wc = top2proj(reduced(PA, k, i))
        Ci = embed(P, k, i) @ C @ embed(Q, k, i)
        out.append(Ci)
        eigs.append((wr, wc))
    return C, out, eigs


def D_val(F, A, k, return_all=False):
    C, Cs, eigs = compressions(F, A, k)
    r0 = r_val(C, k)
    ri = []
    for Ci in Cs:
        n2 = np.vdot(Ci, Ci).real
        ri.append(q_val(Ci, k) / n2 if n2 > 1e-300 * max(1, np.vdot(C, C).real) else np.inf)
    D = min(ri) - r0
    if return_all:
        return D, r0, ri, eigs
    return D


def unpack(x, k):
    n = 3 ** k
    z = x[: 4 * n] + 1j * x[4 * n:]
    F = z[: 2 * n].reshape(n, 2)
    A = z[2 * n:].reshape(n, 2)
    return F, A


def pack(F, A):
    z = np.concatenate([F.ravel(), A.ravel()])
    return np.concatenate([z.real, z.imag])


def rand_FA(k, rng):
    n = 3 ** k
    F = (rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))) / np.sqrt(2)
    A = (rng.standard_normal((n, 2)) + 1j * rng.standard_normal((n, 2))) / np.sqrt(2)
    return F, A


def nu3_and_grads(F, k):
    """Smallest eigenvalue of each copy-i reduced op of proj(F), plus d nu/d conj(F)."""
    S = F.conj().T @ F
    Si = np.linalg.inv(S)
    P = F @ Si @ F.conj().T
    n = F.shape[0]
    res = []
    for i in range(k):
        rho = reduced(P, k, i)
        w, V = np.linalg.eigh(rho)
        v = V[:, 0]
        M = embed(np.outer(v, v.conj()), k, i)
        g = (np.eye(n) - P) @ M @ F @ Si
        res.append((w[0], g))
    return res
