"""Stage 4: round the facially reduced dual to rationals, project exactly onto the identity, verify exactly.

Certificate (all rational):  for every orbit o not in the isotropy-zero set,
    obj_o = sum_k < N_k Z_k N_k^T , G_k^{(o)} >      (kappa = 0)
with Z_k PSD (checked by exact LDL^T).  Since G_k(x(z)) is the Gram matrix of explicit cubic vectors of
z (x) z (x) zbar, PSD for every z, and x_o(z) = 0 on the isotropy-zero orbits for isotropic z, this gives
Q_4(z) |z|^2 = sum_k <Y_k, G_k(x_sym(z))> >= 0 for every isotropic z."""
import numpy as np, pickle, sys, time
from fractions import Fraction as Fr
from math import lcm
import scipy.linalg as sl
import exact4_cert as E

t0 = time.time()
red = pickle.load(open('exact4_reduced.pkl', 'rb'))
Zs = red['Zs']
print('loaded reduced dual, margin t = %.4e' % red['t'])
R = E.R
DEN = 10 ** 6

# exact reduced coefficients C_k^{(o)} = N^T (Gint/L) N  via integer arithmetic
for b in E.blocks:
    Nq = b['Nq']
    D = lcm(*[v.denominator for r in Nq for v in r])
    Nint = np.array([[int(v * D) for v in r] for r in Nq], dtype=object)
    b['ND'] = D
    G = b['Gint'].astype(object)  # (m, m, norb)
    # C_int[o] = Nint^T G[:,:,o] Nint ; exact C = C_int / (D^2 L)
    b['Cint'] = [Nint.T.dot(G[:, :, o]).dot(Nint) for o in range(R.norb)]
    b['Cden'] = D * D * b['L']
print('exact coefficients built (%.0fs)' % (time.time() - t0))

# variables: upper-triangular entries of each Z_k
var = []
for bi, b in enumerate(E.blocks):
    for a in range(b['f']):
        for c in range(a, b['f']):
            var.append((bi, a, c))
nv = len(var)


def row(o):
    r = []
    for (bi, a, c) in var:
        b = E.blocks[bi]
        v = Fr(int(b['Cint'][o][a, c]), b['Cden'])
        if a != c:
            v += Fr(int(b['Cint'][o][c, a]), b['Cden'])
        r.append(v)
    return r


rows = {o: row(o) for o in E.eq_orbs}
rhs = {o: Fr(R.obj[o]).limit_denominator(1 << 20) for o in E.eq_orbs}
assert all(abs(float(rhs[o]) - R.obj[o]) < 1e-15 for o in E.eq_orbs)
# rounded starting point
z0 = []
for (bi, a, c) in var:
    z0.append(Fr(float(Zs[bi][a, c])).limit_denominator(DEN))
res = {o: rhs[o] - sum(r * v for r, v in zip(rows[o], z0)) for o in E.eq_orbs}
print('max rounded residual %.2e' % max(abs(float(v)) for v in res.values()))

# independent rows (numerically), exact min-norm correction on them
Af = np.array([[float(v) for v in rows[o]] for o in E.eq_orbs])
_, Rr, piv = sl.qr(Af.T, pivoting=True)
rank = int((np.abs(np.diag(Rr)) > 1e-9 * abs(Rr[0, 0])).sum())
I = [E.eq_orbs[i] for i in sorted(piv[:rank])]
print('rank %d of %d rows' % (rank, len(E.eq_orbs)))
AI = [rows[o] for o in I]
nz = [j for j in range(nv) if any(r[j] != 0 for r in AI)]
# M = A_I A_I^T (exact), solve M lam = res_I
M = [[sum(AI[i][j] * AI[k][j] for j in nz) for k in range(rank)] for i in range(rank)]
bvec = [res[o] for o in I]


def solve_exact(M, bvec):
    n = len(M)
    A = [M[i][:] + [bvec[i]] for i in range(n)]
    for col in range(n):
        p = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[p] = A[p], A[col]
        pv = A[col][col]
        A[col] = [v / pv for v in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                fct = A[r][col]
                A[r] = [x - fct * y for x, y in zip(A[r], A[col])]
    return [A[i][n] for i in range(n)]


lam = solve_exact(M, bvec)
z1 = z0[:]
for j in nz:
    z1[j] += sum(lam[i] * AI[i][j] for i in range(rank))
# exact check of ALL equality rows
bad = [o for o in E.eq_orbs if rhs[o] - sum(r * v for r, v in zip(rows[o], z1)) != 0]
print('exact identity check on all %d non-zero-orbit coefficients: %s' % (len(E.eq_orbs), 'OK' if not bad else 'FAILED %s' % bad))
print('max correction %.2e (%.0fs)' % (max(abs(float(a - b)) for a, b in zip(z1, z0)), time.time() - t0))


def ldl_psd(Z):
    """exact test of PSD via symmetric Gaussian elimination (LDL^T with zero-pivot handling)."""
    n = len(Z)
    A = [r[:] for r in Z]
    for k in range(n):
        if A[k][k] < 0:
            return False, k
        if A[k][k] == 0:
            if any(A[k][j] != 0 for j in range(k + 1, n)):
                return False, k
            continue
        for i in range(k + 1, n):
            if A[i][k] != 0:
                f = A[i][k] / A[k][k]
                for j in range(k + 1, n):
                    A[i][j] -= f * A[k][j]
    return True, None


allpsd = True
Zex = []
for bi, b in enumerate(E.blocks):
    f = b['f']
    Z = [[Fr(0)] * f for _ in range(f)]
    for j, (bb, a, c) in enumerate(var):
        if bb == bi:
            Z[a][c] = z1[j]; Z[c][a] = z1[j]
    ok, where = ldl_psd(Z)
    allpsd &= ok
    Zex.append(Z)
    mineig = np.linalg.eigvalsh(np.array([[float(v) for v in r] for r in Z])).min()
    print('  block %s: Z_k %dx%d exact PSD: %s  (min eig %.3e)' % (b['lam'], f, f, ok, mineig))
print('ALL Z_k PSD (exact): %s;  identity exact: %s' % (allpsd, not bad))
pickle.dump(dict(Z=Zex, N=[b['Nq'] for b in E.blocks], lam=[b['lam'] for b in E.blocks]), open('exact4_certificate.pkl', 'wb'))
