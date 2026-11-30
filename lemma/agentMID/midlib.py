"""agentMID library: loaders for PROBE's point set, local invariants, qubit rotation, spin-flip test, product distance."""
import sys, glob, itertools, math, collections, torch, numpy as np
sys.path.insert(0, '/home/user/MAJOR/lemma/agentMID')
from plib import *
L = '/home/user/MAJOR/lemma/'
CD = torch.complex128

def load_points():
    """Same loading as agentPROBE/t3.py (read-only)."""
    src = open(L + 'agentPROBE/t3.py').read().split("print('points:'")[0]
    src = src.replace("sys.path.insert(0,'.'); from plib import *", "")
    g = {'torch': torch, 'glob': glob, 'math': math, 'collections': collections, 'itertools': itertools}
    g.update({k: v for k, v in globals().items() if not k.startswith('__')})
    exec(src, g)
    return g['pts']

def ptrace(C, n, J):
    T = C.reshape([3] * (2 * n))
    for i in sorted(J, reverse=True):
        m = T.dim() // 2; T = torch.diagonal(T, dim1=i, dim2=m + i).sum(-1)
    return T

def S_k(C, n):
    nr = torch.sum(abs(C) ** 2).item()
    return [sum(torch.sum(abs(ptrace(C, n, J)) ** 2).item() for J in itertools.combinations(range(n), m)) / nr for m in range(1, n + 1)]

def frames(C, r=2):
    U, S, Vh = torch.linalg.svd(C)
    return U[:, :r], Vh[:r].conj().T, S[:r]

def rho1(Xm, n, i):
    M = Xm.T.reshape(Xm.shape[1], *([3] * n)).movedim(i + 1, 0).reshape(3, -1)
    return M @ M.conj().T

def joint_support(C, n):
    """per site: eigen of rho_ran+rho_cor; returns lam3 (relative), unitary basis (cols: top, mid, null)"""
    X, Y, s = frames(C)
    out = []
    for i in range(n):
        R = rho1(X, n, i) + rho1(Y, n, i)
        e, V = torch.linalg.eigh(R)
        out.append((e[0].item() / e[-1].item(), V.flip(1)))
    return out

def rotate_local(C, n, Us):
    """C -> (x)U_i^dag C (x)U_i, i.e. express in the basis given by columns of U_i."""
    T = C.reshape([3] * (2 * n))
    for i, U in enumerate(Us):
        T = torch.tensordot(U.conj().T, T, dims=([1], [i])).movedim(0, i)
        T = torch.tensordot(T, U, dims=([n + i], [0])).movedim(-1, n + i)
    return T.reshape(C.shape)

def qubit_block(C, n):
    idx = [int(''.join(map(str, w)), 3) for w in itertools.product([0, 1], repeat=n)]
    idx = torch.tensor(idx)
    return C[idx][:, idx], idx

def spinflip_defect(Cq, n):
    """qubit C: M = C (sigma_y^{xn})^T ; return |Sym M|/|M|, and the identity check value"""
    sy = torch.tensor([[0, -1j], [1j, 0]], dtype=CD)
    Sy = sy
    for _ in range(n - 1): Sy = torch.kron(Sy, sy)
    M = Cq @ Sy.T
    return (torch.linalg.norm(M + M.T) / 2 / torch.linalg.norm(M)).item()

def prod_dist2(vecs, n, iters=300, starts=20, seed=0):
    """min over unit v in span(vecs) of 1 - max product overlap^2 (alternating), i.e. squared dist to Segre."""
    g = torch.Generator().manual_seed(seed)
    B = torch.stack(vecs, 1)  # D x r orthonormal
    best = 1.0
    for st in range(starts):
        fs = [torch.randn(3, dtype=CD, generator=g) for _ in range(n)]
        fs = [f / torch.linalg.norm(f) for f in fs]
        for it in range(iters):
            # product p ; best v in span = proj of p ; then update p by ALS on v
            p = fs[0]
            for f in fs[1:]: p = torch.kron(p, f)
            c = B.conj().T @ p; v = B @ c; v = v / torch.linalg.norm(v)
            T = v.reshape([3] * n)
            for i in range(n):
                Ti = T
                for j in range(n - 1, -1, -1):
                    if j != i: Ti = torch.tensordot(Ti, fs[j].conj(), dims=([j], [0])) if j > i else Ti
                # simpler: contract all others
                Ti = T.movedim(i, 0).reshape(3, -1)
                q_ = torch.ones(1, dtype=CD)
                for j in range(n):
                    if j != i: q_ = torch.kron(q_, fs[j])
                f = Ti @ q_.conj(); fs[i] = f / torch.linalg.norm(f)
        p = fs[0]
        for f in fs[1:]: p = torch.kron(p, f)
        ov = torch.linalg.norm(B.conj().T @ p).item() ** 2
        best = min(best, 1 - ov)
    return best

def prod_op_overlap(C, n, i, starts=6, seed=0, iters=200):
    """max over G (2-plane at site i) and unit a_j (j!=i) of |<C, P_G^{(i)} (x) (x)_j |a_j><a_j|>|^2 / (2 |C|^2)."""
    g = torch.Generator().manual_seed(seed)
    Cn = C / torch.linalg.norm(C)
    T = Cn.reshape([3] * (2 * n))
    best = 0.0; bestpar = None
    for st in range(starts):
        V = torch.randn(3, 2, dtype=CD, generator=g)
        A = [torch.randn(3, dtype=CD, generator=g) for _ in range(n)]
        pr = [torch.view_as_real(V).clone().requires_grad_()] + [torch.view_as_real(a).clone().requires_grad_() for a in A]
        opt = torch.optim.LBFGS(pr, max_iter=iters, line_search_fn='strong_wolfe', tolerance_grad=1e-12, tolerance_change=1e-15)
        def ov():
            Vc = torch.linalg.qr(torch.view_as_complex(pr[0]))[0]; P = Vc @ Vc.conj().T
            X = T
            # contract sites in decreasing order to keep indices simple: build full operator overlap <C, O>
            ops = []
            for j in range(n):
                if j == i: ops.append(P)
                else:
                    a = torch.view_as_complex(pr[1 + j]); a = a / torch.linalg.norm(a); ops.append(torch.outer(a, a.conj()))
            # <C,O> = sum C_{r,c} conj(O_{r,c}) ; contract site by site
            Y = X
            for j in range(n):
                m = Y.dim() // 2
                Y = torch.tensordot(Y, ops[j].conj(), dims=([0, m], [0, 1]))
            return torch.abs(Y) ** 2 / 2
        def cl():
            opt.zero_grad(); v = -ov(); v.backward(); return v
        opt.step(cl)
        v = ov().item()
        if v > best: best = v
    return best

def dist2_M(C, n, starts=4):
    """squared distance of C/|C| to the cone of minimisers {c P_G^{(i)} (x) (x)|a_j><a_j|}."""
    return 1 - max(prod_op_overlap(C, n, i, starts=starts, seed=i) for i in range(n))
