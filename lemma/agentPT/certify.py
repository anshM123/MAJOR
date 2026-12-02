"""Exact certificate that PT fails for a rank-2 operator C = X Y^dag with Gaussian-integer X, Y.

Usage: python3 -I certify.py params.npy n d L   (params as saved by search.py; L = rounding scale)
Writes cert_n{n}.npz with the integer data (X columns exactly orthogonal, Y arbitrary).

Exact facts used:
 * U = X diag(a,b)^(-1/2) is an isometry, W = Y diag(a,b)^(1/2), C = U W^dag = X Y^dag.
 * K = M Kt M with M = diag(1, t, 1/t, 1), t = sqrt(b/a), Kt_{(c,e),(c',e')} = <x_c y_e | Wop | x_c' y_e'>.
 * min over logical frames of <tau|K|tau> = lambda_min(R), R = Re(B^dag K B) (Cartesian spin-1 basis).
 * PT fails  <=>  R - (3/2) q I is positive definite, q = Tr(K F) = Tr(Kt F) (rational).
All arithmetic below is exact: integers, Fractions, and the quadratic field Q(t).
"""
import sys; sys.path.insert(0, "/home/user/MAJOR/lemma/agentPT")
import numpy as np, itertools
from fractions import Fraction as Fr

fn, n, d, L = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
D = d ** n
p = np.load(fn); z = p[:4 * D] + 1j * p[4 * D:]; X = z[:2 * D].reshape(D, 2); Y = z[2 * D:].reshape(D, 2)
C = X @ Y.conj().T
Uf, S_, Vh = np.linalg.svd(C); U = Uf[:, :2]; W = C.conj().T @ U
W = W / np.abs(W).max()

def gi(v):  # round to Gaussian integers, as (re, im) python-int object arrays
    return (np.round(v.real * L).astype(np.int64).astype(object), np.round(v.imag * L).astype(np.int64).astype(object))

def cdot(a, b):  # sum conj(a) b, Gaussian integers
    ar, ai = a; br, bi = b
    return (int(np.sum(ar * br + ai * bi)), int(np.sum(ar * bi - ai * br)))

x0 = gi(U[:, 0]); x1r = gi(U[:, 1])
a = cdot(x0, x0)[0]
g = cdot(x0, x1r)  # <x0, x1r>
# x1 = a*x1r - <x0,x1r> x0   (exactly orthogonal to x0)
x1 = (a * x1r[0] - (g[0] * x0[0] - g[1] * x0[1]), a * x1r[1] - (g[0] * x0[1] + g[1] * x0[0]))
assert cdot(x0, x1) == (0, 0)
b = cdot(x1, x1)[0]
# Exact counterexample: C = X Y^dag with X = [x0, x1] and Gaussian-integer Y chosen so that
# x_e y_e^dag ~ kappa * U_e W_e^dag (kappa = L sqrt b): y0 = round(L sqrt(b/a) W0), y1 = round(L W1).
y0 = gi(W[:, 0] * np.sqrt(b / a))
y1 = gi(W[:, 1])
xs = [x0, x1]; ys = [y0, y1]
avec = [a, b]

# exact Kt scaled by 5^n:  Wop' = prod_j (5 I - 2 Swap_j)
def outer(xv, yv):  # x (x) y as complex tensor (re, im) of shape (D, D)
    return (np.multiply.outer(xv[0], yv[0]) - np.multiply.outer(xv[1], yv[1]),
            np.multiply.outer(xv[0], yv[1]) + np.multiply.outer(xv[1], yv[0]))

def applyW(Z):
    out = []
    for T in Z:
        T = T.reshape([d] * (2 * n))
        for j in range(n):
            T = 5 * T - 2 * np.swapaxes(T, j, n + j)
        out.append(T.reshape(D, D))
    return tuple(out)

Zs = [outer(xs[c], ys[e]) for c in range(2) for e in range(2)]
WZ = [applyW(Z) for Z in Zs]
def zdot(A, Bm):
    return (int(np.sum(A[0] * Bm[0] + A[1] * Bm[1])), int(np.sum(A[0] * Bm[1] - A[1] * Bm[0])))
Kt = [[zdot(Zs[i], WZ[j]) for j in range(4)] for i in range(4)]  # Gaussian ints, = 5^n * Kt_true
for i in range(4):
    for j in range(4):
        assert Kt[i][j][0] == Kt[j][i][0] and Kt[i][j][1] == -Kt[j][i][1]

# q*5^n = Tr(Kt F)
Fidx = {0: 0, 1: 2, 2: 1, 3: 3}
q5 = sum(Kt[i][Fidx[i]][0] for i in range(4))
assert sum(Kt[i][Fidx[i]][1] for i in range(4)) == 0
# N = ||C||^2 = Tr(X^dag X Y^dag Y) = a*|y0|^2 + b*|y1|^2 (X columns orthogonal)
N = a * cdot(y0, y0)[0] + b * cdot(y1, y1)[0]

# Quadratic field Q(t), t^2 = rho = b/a.  element = (alpha, beta) meaning alpha + beta t
rho = Fr(b, a)
class Q:
    def __init__(s, al, be=0): s.al = Fr(al); s.be = Fr(be)
    def __add__(s, o): o = o if isinstance(o, Q) else Q(o); return Q(s.al + o.al, s.be + o.be)
    __radd__ = __add__
    def __sub__(s, o): o = o if isinstance(o, Q) else Q(o); return Q(s.al - o.al, s.be - o.be)
    def __mul__(s, o):
        o = o if isinstance(o, Q) else Q(o)
        return Q(s.al * o.al + s.be * o.be * rho, s.al * o.be + s.be * o.al)
    __rmul__ = __mul__
    def sign(s):
        A, Bb = s.al, s.be
        if Bb == 0: return (A > 0) - (A < 0)
        if A == 0: return (Bb > 0) - (Bb < 0)
        if A > 0 and Bb > 0: return 1
        if A < 0 and Bb < 0: return -1
        # opposite signs: compare A^2 with B^2 rho
        c = A * A - Bb * Bb * rho
        return ((A > 0) - (A < 0)) * ((c > 0) - (c < 0))
    def __float__(s): return float(s.al) + float(s.be) * float(rho) ** 0.5
tQ = Q(0, 1); tinvQ = Q(0, Fr(1) / rho)  # 1/t = t/rho
Mdiag = [Q(1), tQ, tinvQ, Q(1)]
# K = M Kt M / 5^n, complex entries as (re: Q, im: Q)
K = [[(Mdiag[i] * Mdiag[j] * Fr(Kt[i][j][0], 5 ** n), Mdiag[i] * Mdiag[j] * Fr(Kt[i][j][1], 5 ** n)) for j in range(4)] for i in range(4)]
# Cartesian basis: B_j = vec(sigma_j eps)/sqrt2 ; Re(B^dag K B) = (1/2) Re(b^dag K b) with b = vec(sigma_j eps)
bvecs = [  # entries (re, im) of vec(sigma_j eps), index 2c+e
    [(-1, 0), (0, 0), (0, 0), (1, 0)],   # sigma_x eps = diag(-1, 1)
    [(0, 1), (0, 0), (0, 0), (0, 1)],    # sigma_y eps = i I
    [(0, 0), (1, 0), (1, 0), (0, 0)],    # sigma_z eps = [[0,1],[1,0]]
]
def Rentry(j, k):
    tot = Q(0)
    for i1 in range(4):
        for i2 in range(4):
            br, bi = bvecs[j][i1]; cr, ci = bvecs[k][i2]
            if (br, bi) == (0, 0) or (cr, ci) == (0, 0): continue
            # conj(b) * K * c, real part
            kr, ki = K[i1][i2]
            # conj(b) = br - i bi ; product (br - i bi)(kr + i ki)(cr + i ci)
            pr = kr * br + ki * bi; pi = ki * br - kr * bi   # (br - i bi)(kr + i ki)
            tot = tot + (pr * cr - pi * ci)
    return tot * Fr(1, 2)
R = [[Rentry(j, k) for k in range(3)] for j in range(3)]
q = Fr(q5, 5 ** n)
mu = Fr(3 ** n, 5 ** n) / 3
Mm = [[R[j][k] - (Fr(3, 2) * q if j == k else 0) for k in range(3)] for j in range(3)]
m1 = Mm[0][0]
m2 = Mm[0][0] * Mm[1][1] - Mm[0][1] * Mm[1][0]
m3 = (Mm[0][0] * (Mm[1][1] * Mm[2][2] - Mm[1][2] * Mm[2][1]) - Mm[0][1] * (Mm[1][0] * Mm[2][2] - Mm[1][2] * Mm[2][0])
      + Mm[0][2] * (Mm[1][0] * Mm[2][1] - Mm[1][1] * Mm[2][0]))
print('n=%d d=%d L=%d  a=%d b=%d' % (n, d, L, a, b))
print('q/(mu N) =', float(q / mu / N), '  N =', N)
print('R/(mu N) =', np.array([[float(R[j][k]) / float(mu * N) for k in range(3)] for j in range(3)]).round(4).tolist())
print('leading minors of R - 1.5 q I: signs', m1.sign(), m2.sign(), m3.sign(), ' values', float(m1), float(m2), float(m3))
# rank check: X columns orthogonal & nonzero; Y Gram determinant
gy = [[cdot(ys[i], ys[j]) for j in range(2)] for i in range(2)]
detY = gy[0][0][0] * gy[1][1][0] - (gy[0][1][0] ** 2 + gy[0][1][1] ** 2)
print('rank: a>0,b>0:', a > 0 and b > 0, ' det(Y^dag Y) =', detY, '>0:', detY > 0)
ok = m1.sign() > 0 and m2.sign() > 0 and m3.sign() > 0 and detY > 0
# min over frames of <tau|K|tau> minus 1.5 q, numerically (for the report)
Rf = np.array([[float(R[j][k]) for k in range(3)] for j in range(3)])
print('lambda_min(R)/(mu N) = %.6f   1.5 q/(mu N) = %.6f   PT slack (3q-2lmin)/(mu N) = %.6f' % (
    np.linalg.eigvalsh(Rf)[0] / float(mu * N), 1.5 * float(q / mu / N), (3 * float(q) - 2 * np.linalg.eigvalsh(Rf)[0]) / float(mu * N)))
print('EXACT: PT FAILS' if ok else 'not certified')
np.savez_compressed('cert_n%d_d%d.npz' % (n, d), x0r=np.array(x0[0], dtype=object), x0i=np.array(x0[1], dtype=object),
                    x1r=np.array(x1[0], dtype=object), x1i=np.array(x1[1], dtype=object),
                    y0r=np.array(y0[0], dtype=object), y0i=np.array(y0[1], dtype=object),
                    y1r=np.array(y1[0], dtype=object), y1i=np.array(y1[1], dtype=object), allow_pickle=True)
