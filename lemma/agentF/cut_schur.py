"""Cut (Schmidt) decomposition of the pair (S_A, S_B) and the Schur-product route.

z = sum_k s_k a_k (x) b_k across A|B.  With X_kl = a_k a_l^dag (on A), Y_kl = b_k b_l^dag (on B), c_kl = s_k s_l:
   S_A = sum c_kl c_mp  G^A[(kl),(mp)] G^B[(kl),(mp)],   G[(kl),(mp)] = <X_kl, X_mp>_q
   S_B = sum c_kl c_mp  H^A[(kl),(mp)] H^B[(kl),(mp)],   H[(kl),(mp)] = <X_kl, conj X_mp>_q
with <X, Y>_q = sum_{K subset A} (-1/2)^{|A\\K|} <Tr_{A\\K} X, Tr_{A\\K} Y>_HS.  Hence
   S_A +- S_B = 1/2 c^T [ (G^A+H^A) o (G^B+-H^B) + (G^A-H^A) o (G^B-+H^B) ] c,
so the pair |S_B| <= S_A follows by Schur if G^X +- H^X are PSD on both sides.  We test that hypothesis."""
import numpy as np, itertools, sys
sys.path.insert(0, '/home/user/MAJOR/lemma/agentD')
from lib import rand_z, isotropize, SA_SB


def ptrace_keep(X, keep, nA):
    """X operator on (C^3)^{nA}; return Tr over sites not in keep."""
    T = X.reshape([3] * (2 * nA))
    drop = [s for s in range(nA) if s not in keep]
    for cnt, s in enumerate(sorted(drop, reverse=True)):
        m = T.ndim // 2
        T = np.trace(T, axis1=s, axis2=s + m)
    d = 3 ** len(keep)
    return T.reshape(d, d)


def qform(Xs, nA, conj=False):
    m = len(Xs)
    G = np.zeros((m, m), complex)
    for r in range(nA + 1):
        for K in itertools.combinations(range(nA), r):
            P = [ptrace_keep(X, K, nA) for X in Xs]
            w = (-0.5) ** (nA - r)
            for i in range(m):
                for j in range(m):
                    Y = P[j].conj() if conj else P[j]
                    G[i, j] += w * np.vdot(P[i], Y)
    return G


def analyse(z, n, nA):
    M = z.reshape(3 ** nA, -1)
    U, s, Vh = np.linalg.svd(M)
    r = int((s > 1e-10).sum())
    a = [U[:, k] for k in range(r)]; b = [Vh[k] for k in range(r)]  # z = sum s_k a_k (x) b_k
    idx = [(k, l) for k in range(r) for l in range(r)]
    XA = [np.outer(a[k], a[l].conj()) for k, l in idx]
    XB = [np.outer(b[k], b[l].conj()) for k, l in idx]
    GA, HA = qform(XA, nA), qform(XA, nA, True)
    GB, HB = qform(XB, n - nA), qform(XB, n - nA, True)
    c = np.array([s[k] * s[l] for k, l in idx])
    SA = np.real(c @ (GA * GB) @ c); SB = np.real(c @ (HA * HB) @ c)
    SA0, SB0 = SA_SB(z, n)
    herm = lambda X: 0.5 * (X + X.conj().T)
    ev = {nm: np.linalg.eigvalsh(herm(X)).min() for nm, X in
          [('GA+HA', GA + HA), ('GA-HA', GA - HA), ('GB+HB', GB + HB), ('GB-HB', GB - HB)]}
    return r, (SA - SA0, SB - SB0), ev


rng = np.random.default_rng(3)
w = np.array([1, 1j, 0]) / np.sqrt(2)
print('identity check and min eigenvalues of G +- H on each side:')
cases = []
for (n, nA) in [(2, 1), (3, 1), (4, 2)]:
    cases.append(('random isotropic n=%d cut %d|%d' % (n, nA, n - nA), isotropize(rand_z(n, rng)), n, nA))
# Schmidt rank 2 across the cut, non-real local spans
x2 = rng.standard_normal((2, 9)) + 1j * rng.standard_normal((2, 9))
y2 = rng.standard_normal((2, 9)) + 1j * rng.standard_normal((2, 9))
zr2 = isotropize(np.kron(x2[0], y2[0]) + np.kron(x2[1], y2[1]))
cases.append(('Schmidt rank 2 (complex spans) n=4 cut 2|2', zr2, 4, 2))
xr = rng.standard_normal((2, 9)); yr = rng.standard_normal((2, 9))
zr2r = np.kron(xr[0], yr[0]) + 1j * np.kron(xr[1], yr[1]); zr2r = isotropize(zr2r)
cases.append(('Schmidt rank 2, REAL local spans, n=4 cut 2|2', zr2r, 4, 2))
cases.append(('product w(x)w (x) real, n=4 cut 2|2', isotropize(np.kron(np.kron(w, w), rng.standard_normal(9)) + 0j), 4, 2))
for name, z, n, nA in cases:
    r, err, ev = analyse(z, n, nA)
    print('  %-48s Schmidt rank %d  identity err (%.0e, %.0e)  min eig: %s' % (
        name, r, abs(err[0]), abs(err[1]), ', '.join('%s %+.3f' % kv for kv in ev.items())))
