"""agentPROBE library. C is a (3^n x 3^n) complex torch matrix (rows = range)."""
import itertools, math, numpy as np, torch
torch.set_default_dtype(torch.float64)
D = 3

def Wn(C, n, s):
    """W^{(x)n} vec C with W = I - s|Omega><Omega| on (row_i, col_i): q(C) = <C, Wn C>."""
    T = C.reshape([D] * (2 * n))
    for i in range(n):
        tr = torch.diagonal(T, dim1=i, dim2=n + i).sum(-1)          # Tr_i, dims removed
        eye = torch.eye(D, dtype=C.dtype)
        # re-insert identity on (i, n+i)
        T2 = tr.unsqueeze(-1).unsqueeze(-1) * eye                    # (..., D, D) at end
        T2 = torch.movedim(T2, (-2, -1), (i, n + i))
        T = T - s * T2
    return T.reshape(C.shape)

def q(C, n, s):
    return torch.real(torch.sum(C.conj() * Wn(C, n, s)))

def q_brute(C, n, s):
    T = C.reshape([D] * (2 * n)); out = 0.0
    for k in range(n + 1):
        for J in itertools.combinations(range(n), k):
            X = T
            for i in sorted(J, reverse=True):
                m = X.dim() // 2
                X = torch.diagonal(X, dim1=i, dim2=m + i).sum(-1)
            out += (-s) ** k * torch.sum(torch.abs(X) ** 2).item()
    return out

def pair_proj(C, n, i, j, sign):
    """(P_sign^{ij} (x) I) C: acts on the RANGE (row) indices i, j."""
    T = C.reshape([D] * (2 * n))
    return (0.5 * (T + sign * T.transpose(i, j))).reshape(C.shape)

def PI_terms(C, n, s, i, j):
    Cp, Cm = pair_proj(C, n, i, j, +1), pair_proj(C, n, i, j, -1)
    X = 2 * torch.abs(torch.sum(Cp.conj() * Wn(Cm, n, s)))
    Y = q(Cp, n, s) + q(Cm, n, s)
    return Y, X

def lowrank(p, N):
    X = torch.complex(p[0], p[1]); Y = torch.complex(p[2], p[3])
    return X @ Y.conj().T

def range_basis(C, r=2, tol=1e-9):
    U, S, Vh = torch.linalg.svd(C)
    k = int((S > tol * S[0]).sum()); k = min(k, r) if r else k
    return U[:, :k].T, Vh[:k].conj(), S       # rows = orthonormal range vectors, co-range vectors

def flat_rank(vecs, n, B, tol=1e-8):
    """rank of Tr_{B^c} P_X on sites B, P_X = projector onto span(vecs)."""
    rest = [k for k in range(n) if k not in B]
    Ms = [v.reshape([D] * n).permute(list(B) + rest).reshape(D ** len(B), -1) for v in vecs]
    M = torch.cat(Ms, 1)
    sv = torch.linalg.svdvals(M)
    return int((sv > tol * sv[0]).sum())

def eps_J(vecs, n, J):
    k = len(J); rest = [t for t in range(n) if t not in J]
    Ms = [v.reshape([D] * n).permute(list(J) + rest).reshape(D ** k, -1) for v in vecs]
    dJ, dc = D ** k, D ** (n - k); e = 0.0
    for a in range(len(Ms)):
        for b in range(len(Ms)):
            if dJ <= 729:
                R = Ms[a] @ Ms[b].conj().T
                if a == b: R = R - torch.eye(dJ, dtype=R.dtype) / dJ
                val = torch.linalg.matrix_norm(R, ord=2).item()
            else:  # big J: use small side
                if a == b:
                    ev = torch.linalg.eigvalsh(Ms[a].conj().T @ Ms[a]).real
                    lmax = ev.max().item(); lmin = 0.0 if dJ > dc else ev.min().item()
                    val = max(lmax - 1 / dJ, 1 / dJ - lmin)
                else:
                    Qa, Ra = torch.linalg.qr(Ms[a].conj().T)   # Ms[a] = Ra^H Qa^H
                    Qb, Rb = torch.linalg.qr(Ms[b].conj().T)
                    val = torch.linalg.matrix_norm(Ra.conj().T @ (Qa.conj().T @ Qb) @ Rb, ord=2).item()
            e = max(e, val)
    return e

def thmG_slack(vecs, n, s=0.4):
    tot = 0.0
    for k in range(1, n + 1):
        for J in itertools.combinations(range(n), k):
            tot += s ** k * eps_J(vecs, n, J)
    return (13 / 15) ** n - 2 * tot, tot
