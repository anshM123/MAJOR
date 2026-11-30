"""Flag diagnostics for rank-2 C on n qutrits at s = 2/5.

- marginal spectra of range / co-range on a flag set F (flag|residual Schmidt data of the 2-dim range)
- effective flag kernel K_AB (compression of W^{(x)F} to A (x) conj(B)), its min eigenvalue
- crude block-label extraction on F: orthogonal labels P_1,P_2,P_3 (rank 3 each) in the 9-dim block space,
  optimised to minimise diagonal weight; branch statistics.
"""
import numpy as np, sys, itertools
from scipy.optimize import minimize
from scipy.linalg import expm
from dimlib import apply_M, q, ratio, marginal, S


def perm_to_front(C, n, F):
    R = [i for i in range(n) if i not in F]
    order = list(F) + R
    T = C.reshape([3] * (2 * n))
    T = np.transpose(T, order + [n + i for i in order])
    return T.reshape(3 ** n, 3 ** n)


def ranges(C, tol=1e-8):
    u, sv, vh = np.linalg.svd(C)
    r = int((sv > tol * sv[0]).sum())
    return u[:, :r], sv[:r], vh[:r].conj().T


def flag_spectra(C, n, F):
    U, sv, V = ranges(C)
    a = np.sort(np.linalg.eigvalsh(marginal(U, n, F)))[::-1]
    b = np.sort(np.linalg.eigvalsh(marginal(V, n, F)))[::-1]
    return a, b


def support(Mg, tol=1e-6):
    w, v = np.linalg.eigh(Mg)
    return v[:, w > tol * max(w.max(), 1e-300)]


def eff_kernel(A, B, m, s=S):
    """K[(i,j),(k,l)] = <a_i b_j^*, M^{(x)m}(a_k b_l^*)>, A: 3^m x dA, B: 3^m x dB."""
    dA, dB = A.shape[1], B.shape[1]
    basis = [np.outer(A[:, i], B[:, j].conj()) for i in range(dA) for j in range(dB)]
    MB = [apply_M(X, m, s) for X in basis]
    K = np.array([[np.vdot(X, Y) for Y in MB] for X in basis])
    return (K + K.conj().T) / 2


def eff_kernel_for(C, n, F, s=S):
    """Effective flag kernel of C on F (supports of the flag marginals of range / co-range)."""
    U, sv, V = ranges(C)
    A = support(marginal(U, n, F)); B = support(marginal(V, n, F))
    K = eff_kernel(A, B, len(F), s)
    return A.shape[1], B.shape[1], np.linalg.eigvalsh(K).min()


def labels_from(x, d=9, real=True):
    if real:
        Xa = np.zeros((d, d)); iu = np.triu_indices(d, 1); Xa[iu] = x; Xa = Xa - Xa.T
        O = expm(Xa)
    else:
        raise NotImplementedError
    return [O[:, 3 * k:3 * k + 3] for k in range(3)]


def block_proj(Pcols, n, F):
    """Projector P (x) I on full space, with F moved to front (C must be permuted the same way)."""
    P = Pcols @ Pcols.conj().T
    return np.kron(P, np.eye(3 ** (n - len(F))))


def extraction(C, n, F=(0, 1), seed=0, s=S):
    Cp = perm_to_front(C, n, F)
    Cp = Cp / np.linalg.norm(Cp)
    d = 9
    rng = np.random.default_rng(seed)

    def diagw(x):
        Ps = labels_from(x)
        tot = 0
        for P in Ps:
            Pf = block_proj(P, n, F)
            tot += np.linalg.norm(Pf @ Cp @ Pf) ** 2
        return tot

    best = None
    for t in range(4):
        x0 = rng.standard_normal(d * (d - 1) // 2)
        r = minimize(diagw, x0, method="L-BFGS-B", options={"maxiter": 400})
        if best is None or r.fun < best.fun:
            best = r
    Ps = [block_proj(P, n, F) for P in labels_from(best.x)]
    qC = q(Cp, n, s)
    out = {"diag_weight": best.fun, "q": qC}
    qsum = 0; rows = []
    Dsum = sum(P @ Cp @ P for P in Ps)
    out["diag_Wnorm"] = np.linalg.norm(apply_M(Dsum, n, s))
    for a, b in itertools.permutations(range(3), 2):
        Bab = Ps[a] @ Cp @ Ps[b]
        w = np.linalg.norm(Bab) ** 2
        if w < 1e-10:
            continue
        qq = q(Bab, n, s); qsum += qq
        U, sv, V = ranges(Bab)
        ma = np.sort(np.linalg.eigvalsh(marginal(U, n, list(range(len(F))))))[::-1]
        mb = np.sort(np.linalg.eigvalsh(marginal(V, n, list(range(len(F))))))[::-1]
        dA, dB, kmin = eff_kernel_for(Bab, n, list(range(len(F))), s)
        wn = np.linalg.norm(apply_M(Bab, n, s)) / np.sqrt(w)
        ent = -sum(x / 2 * np.log2(x / 2) for x in ma if x > 1e-12)  # entropy of normalised flag marginal of range
        rows.append((a, b, w, qq / w, wn, ma[:4] / ma.sum(), mb[:4] / mb.sum(), dA, dB, kmin, ent))
    out["ET_defect"] = qC - qsum
    out["rows"] = rows
    return out


if __name__ == "__main__":
    np.set_printoptions(precision=4, suppress=True)
    fn = sys.argv[1]; n = int(sys.argv[2])
    X = np.load(fn)
    C = X @ X.conj().T if X.shape[1] == 2 else X
    C = C / np.linalg.norm(C)
    print(fn, "ratio", ratio(C, n))
    for i in range(n):
        a, b = flag_spectra(C, n, [i])
        print(" site", i, "range marg", a, "corange marg", b, "Keff", eff_kernel_for(C, n, [i]))
    for F in [(0, 1), (1, 2)]:
        a, b = flag_spectra(C, n, list(F))
        print(" block", F, "range marg", a[:5], "Keff (dA,dB,lmin)", eff_kernel_for(C, n, list(F)))
    for F in [(0, 1), (2, 3)]:
        ex = extraction(C, n, F)
        print(" EXTRACTION on", F, "diag weight %.4f diagWnorm %.4f q %.4f ET defect %.4f" % (ex["diag_weight"], ex["diag_Wnorm"], ex["q"], ex["ET_defect"]))
        for r in ex["rows"]:
            print("   branch", r[0], r[1], "w %.4f ratio %.4f Wnorm %.4f" % r[2:5], "flagspec", r[5], "co", r[6], "dims", r[7], r[8], "Kmin %.4f ent %.3f" % (r[9], r[10]))
