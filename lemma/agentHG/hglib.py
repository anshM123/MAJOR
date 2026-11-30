"""agentHG library: compressed Werner operator G_P of a range plane, references, criteria."""
import itertools, math, torch
torch.set_default_dtype(torch.float64)
CD = torch.complex128
D = 3


def Gmat(B, n, s=0.4):
    """B: (3^n, 2) frame (columns b_a, need not be orthonormal).
    Returns G[(a,k),(b,l)] = sum_{r,r'} conj(b_a[r]) W^{(x)n}[(r,k),(r',l)] b_b[r'],
    so that q(C) = w^H G w for C = sum_a |b_a><conj(w_a)|, w = (w_1; w_2)."""
    m = B.shape[1]
    X = torch.einsum('ra,pb->abrp', B.conj(), B).reshape([m, m] + [D] * (2 * n))
    eye = torch.eye(D, dtype=CD)
    for i in range(n):
        tr = torch.diagonal(X, dim1=2 + i, dim2=2 + n + i).sum(-1)
        T2 = torch.movedim(tr.unsqueeze(-1).unsqueeze(-1) * eye, (-2, -1), (2 + i, 2 + n + i))
        X = T2 - s * X
    perm = [0] + list(range(2, 2 + n)) + [1] + list(range(2 + n, 2 + 2 * n))
    return X.permute(perm).reshape(m * D ** n, m * D ** n)


def lowdin(B):
    """B (B^H B)^{-1/2} for two columns, via the closed 2x2 square-root formula (autograd-safe)."""
    S = B.conj().T @ B
    det = (S[0, 0] * S[1, 1] - S[0, 1] * S[1, 0]).real.clamp_min(1e-300)
    sd = torch.sqrt(det)
    R = (S + sd * torch.eye(2, dtype=CD)) / torch.sqrt(S[0, 0].real + S[1, 1].real + 2 * sd)
    return B @ torch.linalg.inv(R)


def frame_of(C, tol=1e-9):
    U, S, Vh = torch.linalg.svd(C)
    return U[:, :2]


def lmin(G):
    return torch.linalg.eigvalsh(G)[0]


def opnorm(H):
    ev = torch.linalg.eigvalsh(H)
    return torch.maximum(ev[-1], -ev[0])


def Jsum(B, B0, n, s=0.4):
    """sum_{J != empty} s^|J| || Tr_{J^c}(rho - rho0) ||  (rho = |psi><psi|, psi[a,r] = b_a[r]),
    the generalised Theorem-G distance; J = empty term vanishes for orthonormal frames."""
    tot = 0.0
    P = B.T.reshape([2] + [D] * n); P0 = B0.T.reshape([2] + [D] * n)
    for k in range(1, n + 1):
        for J in itertools.combinations(range(n), k):
            rest = [t for t in range(n) if t not in J]
            perm = [0] + [1 + j for j in J] + [1 + t for t in rest]
            M = P.permute(perm).reshape(2 * D ** k, -1); M0 = P0.permute(perm).reshape(2 * D ** k, -1)
            if 2 * D ** k <= 2 * D ** (n - k) or k <= 3:
                R = M @ M.conj().T - M0 @ M0.conj().T
            else:  # rank <= 4 difference, compute on small side
                A = torch.cat([M, M0], 1)  # columns span
                Qb, _ = torch.linalg.qr(A)
                R = Qb.conj().T @ (M @ M.conj().T - M0 @ M0.conj().T) @ Qb
            tot += s ** k * opnorm(R).item()
    return tot


def trace_dist(B, B0):
    """|| |psi><psi| - |psi0><psi0| ||_1 for psi = vec of frame (norm^2 = 2)."""
    p = B.T.reshape(-1); p0 = B0.T.reshape(-1)
    ov = abs(torch.vdot(p, p0).item()) ** 2
    return 2 * math.sqrt(max(4.0 - ov, 0.0))   # ||xx^H - yy^H||_1 = 2 sqrt(|x|^2|y|^2 - |<x,y>|^2)


def theoremG_slack(B, n, s=0.4):
    """Theorem G slack with the block-norm (sharper than 2*max_ab)."""
    tot = 0.0
    P = B.T.reshape([2] + [D] * n)
    for k in range(1, n + 1):
        for J in itertools.combinations(range(n), k):
            rest = [t for t in range(n) if t not in J]
            M = P.permute([0] + [1 + j for j in J] + [1 + t for t in rest]).reshape(2 * D ** k, -1)
            if k <= n - k or k <= 3:
                R = M @ M.conj().T - torch.eye(2 * D ** k, dtype=CD) / D ** k
                tot += s ** k * opnorm(R).item()
            else:
                ev = torch.linalg.eigvalsh(M.conj().T @ M)   # nonzero eigs of MM^H
                lmax = ev[-1].item(); tot += s ** k * max(lmax - 1 / D ** k, 1 / D ** k)
    return (1 - s / 3) ** n - tot


# ---------- reference parametrisations ----------
def rnd(shape, g, scale=1.0):
    return torch.complex(torch.randn(shape, generator=g), torch.randn(shape, generator=g)) * scale


def kron_list(vs):
    out = vs[0]
    for v in vs[1:]:
        out = torch.kron(out, v)
    return out


def sym_basis(n):
    """orthonormal basis of Sym^n(C^3) as (3^n, dim) matrix."""
    cols = []
    for occ in itertools.combinations_with_replacement(range(D), n):
        v = torch.zeros([D] * n, dtype=CD)
        for p in set(itertools.permutations(occ)):
            v[p] = 1.0
        v = v.reshape(-1); cols.append(v / torch.linalg.vector_norm(v))
    return torch.stack(cols, 1)


def unitary(H):
    A = H - H.conj().T
    return torch.linalg.matrix_exp(A)


def isometry32(Z):
    Q, R = torch.linalg.qr(Z)
    return Q
