"""User's GSCI counterexample at n=3: C = |aaa><aaa| + |bbb><bbb|, <a|b> = 1/2.  Checks (1) min_{i,A,B} R_2(C') = 9/25,
ratio 63/65; (2) SCI_kappa: kappa needed = (R_3 - mu_3)/((1-s)(m - mu_2)), m = min ordinary contraction."""
import sys; sys.path.insert(0, '/home/user/MAJOR/lemma/agentGS')
from gslib import *
from remlib import min_contraction
from fractions import Fraction as Fr
n = 3; s = s0
a = torch.tensor([1, 0, 0], dtype=CD); b = torch.tensor([0.5, 3 ** 0.5 / 2, 0], dtype=CD)
Y = torch.stack([kron(a, a, a), kron(b, b, b)], 1); Z = Y.clone()
C = from_YZ(Y, Z); Rn = R(C, n, s).item()
print('R_3 =', Rn, ' 1701/8125 =', 1701 / 8125, ' R_3/mu_3 =', Rn / mu(3))
gs = []
for i in range(n):
    Q, TY, TZ, Ys, Zs = qmat(Y, Z, n, i)
    r = rank2_min(Q, len(TY), len(TZ), starts=3000, iters=400, rng=np.random.default_rng(i))
    vals = np.array([x[0] for x in r])
    gs.append(r[0][0])
    print(f'site {i}: dim V_Y={len(TY)}, dim V_Z={len(TZ)}, g_i={r[0][0]:.12f}  (9/25={9/25}), lam_min(Q)={np.linalg.eigvalsh(Q)[0]:.12f}, max over 3000 local minima={vals.max():.4f}')
g = min(gs)
print('GSCI ratio =', Rn / ((1 - s) * g), ' 63/65 =', 63 / 65)
# exact closed form: pieces are 2x2 N on span{a(x)a, b(x)b}; R_2 = N^dag G^{o2} N / N^dag B^{o2} N
c = Fr(1, 2); sF = Fr(2, 5)
ov = [[Fr(1), c], [c, Fr(1)]]
G = [[ov[k][kp] * ov[lp][l] - sF * ov[l][k] * ov[lp][kp] for kp in range(2) for lp in range(2)] for k in range(2) for l in range(2)]
B = [[ov[k][kp] * ov[lp][l] for kp in range(2) for lp in range(2)] for k in range(2) for l in range(2)]
import sympy as sp
G2 = sp.Matrix(4, 4, lambda x, y: G[x][y] ** 2); B2 = sp.Matrix(4, 4, lambda x, y: B[x][y] ** 2)
G3 = sp.Matrix(4, 4, lambda x, y: G[x][y] ** 3); B3 = sp.Matrix(4, 4, lambda x, y: B[x][y] ** 3)
lam = sp.symbols('lam'); roots = sp.solve(sp.det(G2 - lam * B2), lam)
print('exact generalised eigenvalues of (G^o2, B^o2):', sorted(roots, key=lambda t: float(t)))
M = sp.Matrix([1, 0, 0, 1])
R3 = (M.T * G3 * M)[0] / (M.T * B3 * M)[0]
print('exact R_3(C) =', R3, ' exact ratio =', R3 / ((1 - sF) * min(roots, key=lambda t: float(t))))
# (2) SCI_kappa
m, per, _ = min_contraction(C / C.norm(), n, s, starts=200, rng=np.random.default_rng(5))
kap = (Rn - mu(3)) / ((1 - s) * (m - mu(2)))
print(f'SCI: m = min_(i,x,y) R_2(<x|C|y>) = {m:.10f} (m/mu_2={m/mu(2):.5f}); SCI ratio R_3/((1-s)m) = {Rn/((1-s)*m):.6f}; kappa needed = {kap:.6f}')
