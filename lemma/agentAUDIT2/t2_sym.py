# sympy proofs of the identities used in FS (Lemma 1.1 (N4), Lemma 1.2), MX Lemma 2.3, and mu=(tau+sigma)/4.
import sympy as sp
from itertools import product
I2 = sp.eye(2)
eps = sp.Matrix([[0, 1], [-1, 0]])
def gen(name, r, c):
    return sp.Matrix(r, c, lambda i, j: sp.Symbol(f'{name}{i}{j}'))
def detpair(P, Q):
    return sp.expand(P.trace() * Q.trace() - (P * Q).trace())
def Sb(X0, X, b, bp):
    X0b = X0[:, [b, bp]]; Xb = X[:, [b, bp]]
    return X0b * eps * Xb.T - Xb * eps * X0b.T
def sym(M):
    return (M + M.T) / 2
def Qop(T):
    return -T * eps
lam = sp.Symbol('lam', positive=True)
Lam = sp.diag(lam, 1 / lam)
print('--- (N4): Mhat = D1 (4 N) D2 entrywise, m = 1, 2 ---')
for m in [1, 2]:
    dB = 2 + m
    Up = gen('a', 2, 2); P = gen('p', 2, m); Vp = gen('b', 2, 2); Qm = gen('q', 2, m)
    U0 = sp.Matrix.hstack(I2, sp.zeros(2, m)); U = sp.Matrix.hstack(Up, P)
    V0 = sp.Matrix.hstack(Lam, sp.zeros(2, m)); V = sp.Matrix.hstack(Vp, Qm)
    X = Up.trace() * I2 - Up            # adj U'
    x = eps.T * P
    Y = Lam.inv() * Vp; y = Lam.inv() * Qm
    Y0 = Y - Y.trace() / 2 * I2
    items = {'*': Lam * Y0 * eps * Lam}
    recv = {}
    for b in range(2):
        for r in range(m):
            items[(b, r)] = Lam * sym(eps * sp.eye(2)[:, b] * y[:, r].T) * Lam
    def Nent(rho, beta):
        T = items[beta]
        if rho == '*':
            return sp.expand((X * Qop(T)).trace())
        b, r = rho
        return sp.expand((x[:, r].T * T * sp.eye(2)[:, b])[0, 0])
    labels = ['*'] + [(b, r) for b in range(2) for r in range(m)]
    def plane(lbl):
        if lbl == '*': return (0, 1)
        b, r = lbl
        return tuple(sorted((1 - b, 2 + r)))
    sgn = {}
    ok = True
    for rho in labels:
        for beta in labels:
            Mv = detpair(Sb(U0, U, *plane(rho)), Sb(V0, V, *plane(beta)))
            Nv = 4 * Nent(rho, beta)
            if sp.simplify(Mv - Nv) == 0: s = 1
            elif sp.simplify(Mv + Nv) == 0: s = -1
            else:
                s = None; ok = False
            sgn[(rho, beta)] = s
    # sign pattern must factor as d1(rho) d2(beta)
    fact = all(sgn[(r, b)] == sgn[(r, labels[0])] * sgn[(labels[0], b)] * sgn[(labels[0], labels[0])] for r in labels for b in labels)
    # planes inside the perp space give zero S on both sides
    zero = True
    for b1 in range(2, dB):
        for b2 in range(b1 + 1, dB):
            zero &= (sp.simplify(Sb(U0, U, b1, b2)) == sp.zeros(2, 2)) and (sp.simplify(Sb(V0, V, b1, b2)) == sp.zeros(2, 2))
    print(f'm={m}: every entry = +-4N: {ok}; sign pattern factorises (D1,D2): {fact}; perp-perp planes zero: {zero}')
    print('   sign table', {f'{k[0]}|{k[1]}': v for k, v in sgn.items()} if m == 1 else '')

print('--- MX Lemma 2.3 (D-cost identity) as polynomial identity in (Z, H) with det H = 1 ---')
a, b, c, d = sp.symbols('a b c d'); ac, bc, cc, dc = sp.symbols('ac bc cc dc')  # conj symbols
h1, h2 = sp.symbols('h1 h2', positive=True); et, etc = sp.symbols('eta etac')
Z = sp.Matrix([[a, b], [c, d]]); Zd = sp.Matrix([[ac, cc], [bc, dc]])  # Z^dagger
H = sp.Matrix([[h1, et], [etc, h2]])
J = sp.diag(1, -1)
lhs = (H * Z * H * Zd).trace() - sp.Rational(1, 2) * (H * Z).trace() * (H.T * Zd.T).trace().subs({}) 
# |Tr HZ|^2 = Tr(HZ) * conj(Tr(HZ)); conj(H)=H^T (Hermitian), conj(Z) = Zd^T
trHZ = (H * Z).trace(); trHZc = (H.T * Zd.T).trace()
lhs = (H * Z * H * Zd).trace() - sp.Rational(1, 2) * trHZ * trHZc - b * bc - c * cc
Pm = (Z * H * Zd)[0, 1]; Pmc = (Zd.T * H.T * Z.T)[0, 1]  # conj of P
lhs = lhs - etc * Pm - et * Pmc
tJ = (J * Z * H).trace(); tJc = (J * Zd.T * H.T).trace()
rhs = sp.Rational(1, 2) * tJ * tJc
diff = sp.expand(lhs - rhs)
diff = sp.expand(diff.subs(h1, (1 + et * etc) / h2))
print('MX Lemma 2.3 residual:', sp.simplify(diff))

print('--- FS Lemma 1.3 per-y step: 1/2|y|^2 - 2Re(conj(eta) a1 conj(a2)) = 1/2 |Lam^-1 J Lam y|^2 ---')
# in f-coordinates: a = f^dag Lam y, |y|^2 = a^dag H a, |Lam^-1 J Lam y|^2 = (Ja)^dag H (Ja)
a1, a2, a1c, a2c = sp.symbols('a1 a2 a1c a2c')
av = sp.Matrix([a1, a2]); avc = sp.Matrix([a1c, a2c])
ny = (avc.T * H * av)[0]
nJy = ((J * avc).T * H * (J * av))[0]
res = sp.expand(sp.Rational(1, 2) * ny - (etc * a1 * a2c + et * a1c * a2) - sp.Rational(1, 2) * nJy)
print('residual', sp.simplify(res))

print('--- mu = (tau + sigma)/4 at (2,2), generic matrices (det-beta identity) ---')
def w(Xm, Ym):
    return sp.expand(sum(eps[a_, a2_] * eps[b_, b2_] * Xm[a_, b_] * Ym[a2_, b2_] for a_, a2_, b_, b2_ in product(range(2), repeat=4)))
U0g = gen('u', 2, 2); Ug = gen('U', 2, 2); V0g = gen('v', 2, 2); Vg = gen('V', 2, 2)
mu = sp.expand(w(U0g, V0g) * w(Ug, Vg) - w(Ug, V0g) * w(U0g, Vg))
S_ = lambda X0, X1: X0 * eps * X1.T - X1 * eps * X0.T
T_ = lambda X0, X1: X0.T * eps * X1 - X1.T * eps * X0
sig = detpair(S_(U0g, Ug), S_(V0g, Vg)); tau = detpair(T_(U0g, Ug), T_(V0g, Vg))
print('mu - (tau+sigma)/4 =', sp.expand(mu - (tau + sig) / 4))
print('--- zeta_AB = conj(w(u0,v)) w(u,v0) and E^AB = |w|^2 at (2,2) are checked numerically in t3_num.py ---')
