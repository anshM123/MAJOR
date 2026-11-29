"""Referee check: twisted genus-0 construction (Thms S33-S34), dust solution (Prop S36),
4D constraint identities (S39-S41), and the explicit constants of Secs. S2-S3, S8.

Part A  Thm S34: y = t + A/(t-2) solves (x-2)y^2-4Ay-(x^2+2Ax+A^2+4A-4)=0 with x=2cosh(1/2),
        t=2cosh(1/4); y>A; x_+ = y^2-2A-x > 2cosh 2H. Then a brute-force Farey-tree
        check that every simple closed curve other than alpha has trace > 2cosh H on X_H and
        that the paired length (l_X(g)+l_X(f g))/2 exceeds 2H for every curve with small slope.
Part B  Thm S33 arithmetic: |s|+|Nr-ps| >= p+1 for (r,s) != +-(1,0); w = arcsinh(1/sinh(1/2)).
Part C  Prop S36: Einstein tensor of -dt^2+cos^2 t e^{2phi}(dx^2+dy^2) (symbolic).
Part D  S9: R of dr^2+f^2dx^2+v^2dy^2 and m' = a^3 q d^2/8.
Part E  constants: K of (S13), 2459 of Lemma S17, p_b <= 2, p_b <= 2 sqrt b, 2V <= 3.92 sqrt b,
        c(b) <= 10.97 sqrt b; s0 ~ 1e-25 and eps ~ 240 of Sec. S8; E_dust/E_ext ~ 6.5.
"""
import itertools, math
import mpmath as mp
import sympy as sp

mp.mp.dps = 80
print("=== Part A: Thm S34 ===")
A_, t_ = sp.symbols('A t', positive=True)
x_ = t_**2 - 2                      # 2cosh(1/2) = (2cosh(1/4))^2 - 2
y_ = t_ + A_/(t_ - 2)
quad = (x_ - 2)*y_**2 - 4*A_*y_ - (x_**2 + 2*A_*x_ + A_**2 + 4*A_ - 4)
print("residual of y=t+A/(t-2):", sp.simplify(quad))

def traces_tree(xa, yb, zc, A, depth):
    """Enumerate traces of simple closed curves of the 4-holed sphere (all cuffs equal) via
    Farey flips v -> u z - 2A - v starting from the triple (x,y,z) of (1,0),(0,1),(1,1)."""
    lam = 2*A
    out = {(1, 0): xa, (0, 1): yb, (1, 1): zc}
    # complementary region tree: triples of slopes ((p1,q1),(p2,q2),(p3,q3)) with traces
    frontier = [((((1, 0), xa), ((0, 1), yb), ((1, 1), zc)), (0, 1, 2))]
    seen = set()
    for _ in range(depth):
        new = []
        for tri, idxs in frontier:
            for i in idxs:   # never flip back toward the root (avoids cancellation)
                (s1, v1), (s2, v2), (s3, v3) = tri[i], tri[(i+1) % 3], tri[(i+2) % 3]
                # flipping s1 across edge {s2,s3}: new slope s2+s3 or s2-s3 (whichever != s1)
                cand = [(s2[0]+s3[0], s2[1]+s3[1]), (s2[0]-s3[0], s2[1]-s3[1])]
                cand = [c if (c[0] > 0 or (c[0] == 0 and c[1] > 0)) else (-c[0], -c[1]) for c in cand]
                s1n = s1 if (s1[0] > 0 or (s1[0] == 0 and s1[1] > 0)) else (-s1[0], -s1[1])
                c = [cc for cc in cand if cc != s1n][0]
                key = (c, frozenset([s2, s3]))
                if key in seen:
                    continue
                seen.add(key)
                vn = v2*v3 - lam - v1
                out[c] = vn
                new.append((((c, vn), (s2, v2), (s3, v3)), (1, 2)))
        frontier = new
    return out

def l_of(tr):
    return 2*mp.acosh(tr/2)

def apply(M, s):
    r, q = s
    a = (M[0][0]*r + M[0][1]*q, M[1][0]*r + M[1][1]*q)
    return a if (a[0] > 0 or (a[0] == 0 and a[1] > 0)) else (-a[0], -a[1])

for H in [1, 2, 4, 8, 15]:
    H = mp.mpf(H)
    A = (2*mp.cosh(H/2))**2
    t = 2*mp.cosh(mp.mpf(1)/4)
    x = 2*mp.cosh(mp.mpf(1)/2)
    y = t + A/(t - 2)
    tr = traces_tree(x, y, y, A, 9)
    others = [v for s, v in tr.items() if s != (1, 0)]
    minother = min(others)
    # twist f = [[1,0],[2,1]] (fixes (0,1)); right metric = f^{-1*} X: l_R(g) = l_X(f g)
    f = ((1, 0), (2, 1))
    worst = None
    for s, v in tr.items():
        fs = apply(f, s)
        if fs not in tr:
            continue
        paired = (l_of(v) + l_of(tr[fs]))/2
        worst = paired if worst is None else min(worst, paired)
    print(f"H={float(H):5.1f}: y>A? {y > A}; min trace (curves != alpha) / 2cosh H = {float(minother/(2*mp.cosh(H))):.4f}; "
          f"x_+ = {float(y**2-2*A-x):.4g} vs 2cosh2H = {float(2*mp.cosh(2*H)):.4g}; min paired length/2H over {len(tr)} slopes = {float(worst/(2*H)):.4f}")

print("\n=== Part B: Thm S33 ===")
print("w = arcsinh(1/sinh(1/2)) =", mp.asinh(1/mp.sinh(0.5)), "; 8w =", 8*mp.asinh(1/mp.sinh(0.5)))
for p in [1, 3, 5, 7]:
    N = p*p + 1
    bad = [(r, s) for r in range(-40, 41) for s in range(-40, 41)
           if math.gcd(r, s) == 1 and (r, s) not in [(1, 0), (-1, 0)] and abs(s) + abs(N*r - p*s) < p + 1]
    print(f"p={p}: counterexamples to |s|+|Nr-ps|>=p+1 in box: {bad}")

print("\n=== Part C: Prop S36 dust solution ===")
tt, X, Y = sp.symbols('t x y')
phi = sp.Function('phi')(X, Y)
coords = [tt, X, Y]
g = sp.diag(-1, sp.cos(tt)**2*sp.exp(2*phi), sp.cos(tt)**2*sp.exp(2*phi))
ginv = g.inv()
def christ(a, b, c):
    return sum(ginv[a, d]*(sp.diff(g[d, b], coords[c]) + sp.diff(g[d, c], coords[b]) - sp.diff(g[b, c], coords[d])) for d in range(3))/2
Gam = [[[sp.simplify(christ(a, b, c)) for c in range(3)] for b in range(3)] for a in range(3)]
def ricci(b, c):
    return sp.simplify(sum(sp.diff(Gam[a][b][c], coords[a]) - sp.diff(Gam[a][b][a], coords[c])
                           + sum(Gam[a][a][d]*Gam[d][b][c] - Gam[a][c][d]*Gam[d][b][a] for d in range(3)) for a in range(3)))
Ric = sp.Matrix(3, 3, lambda b, c: ricci(b, c))
Rs = sp.simplify(sum(ginv[a, b]*Ric[a, b] for a in range(3) for b in range(3)))
Gt = sp.simplify(Ric - Rs*g/2 - g)          # G_ab + Lambda g_ab with Lambda = -1
kappa = -sp.exp(-2*phi)*(sp.diff(phi, X, 2) + sp.diff(phi, Y, 2))
rho8 = (1 + kappa)/sp.cos(tt)**2
u = sp.Matrix([-1, 0, 0])                    # u_a for u = d_t
resid = sp.simplify(Gt - rho8*u*u.T)
print("G_ab - g_ab - 8piG rho u_a u_b == 0 :", resid == sp.zeros(3, 3))

print("\n=== Part D: 4D constraint (S39)-(S40) ===")
r = sp.symbols('r')
F = sp.Function('f')(r); V = sp.Function('v')(r)
al, be = sp.diff(F, r)/F, sp.diff(V, r)/V
R_formula = -2*(sp.diff(F, r, 2)/F + sp.diff(V, r, 2)/V + sp.diff(F, r)*sp.diff(V, r)/(F*V))
q = al + be; d = al - be
print("R = -2[q' + (3q^2+d^2)/4] :", sp.simplify(R_formula + 2*(sp.diff(q, r) + (3*q**2 + d**2)/4)) == 0)
qq, dd, aa = sp.symbols('q d a', positive=True)
qp = 3 - (3*qq**2 + dd**2)/4
mprime = sp.diff(aa**3*(1 - qq**2/4), aa)*aa*qq/2 + sp.diff(aa**3*(1 - qq**2/4), qq)*qp
print("m' - a^3 q d^2/8 :", sp.simplify(mprime - aa**3*qq*dd**2/8))
# also verify the general warped-product scalar curvature formula symbolically
Fm = sp.Function('f')(r); Vm = sp.Function('v')(r)
gm = sp.diag(1, Fm**2, Vm**2); cm = [r, X, Y]; gmi = gm.inv()
def ch2(a, b, c):
    return sum(gmi[a, e]*(sp.diff(gm[e, b], cm[c]) + sp.diff(gm[e, c], cm[b]) - sp.diff(gm[b, c], cm[e])) for e in range(3))/2
G2 = [[[sp.simplify(ch2(a, b, c)) for c in range(3)] for b in range(3)] for a in range(3)]
Ric2 = sp.Matrix(3, 3, lambda b, c: sp.simplify(sum(sp.diff(G2[a][b][c], cm[a]) - sp.diff(G2[a][b][a], cm[c])
        + sum(G2[a][a][e]*G2[e][b][c] - G2[a][c][e]*G2[e][b][a] for e in range(3)) for a in range(3))))
Rsc = sp.simplify(sum(gmi[a, b]*Ric2[a, b] for a in range(3) for b in range(3)))
print("warped-product R matches formula:", sp.simplify(Rsc - R_formula) == 0)

print("\n=== Part E: constants ===")
s2 = mp.sqrt(2); xx = 1/s2
S = lambda c0: c0/(1 - xx) + xx/(1 - xx)**2
print("K (S13) =", 6 + 2*S(7), " 42+20sqrt2 =", 42 + 20*s2, " 85+40sqrt2 =", 85 + 40*s2)
print("Lemma S17 multiplicity =", 6 + 2 + 24 + 16*S(42), " 1440+720sqrt2 =", 1440 + 720*s2)
r0 = mp.asinh(1)
w = lambda b: mp.asinh(mp.sqrt((mp.e**(2*b) - 1)/2))
L = lambda b: 2*w(b)*(1 - mp.e**(-b))
pb = lambda b: L(b)/(2*b)
bs_small = [mp.mpf(10)**(-k) for k in range(1, 8)] + [mp.mpf(i)/100 for i in range(1, 100)]
print("max p_b/(2 sqrt b) on (0,1):", max(pb(b)/(2*mp.sqrt(b)) for b in bs_small))
print("max p_b on [1,50]:", max(pb(mp.mpf(b)/10) for b in range(10, 500)))
def dist_b(b): return 2*mp.asinh(mp.e**(-b))
V = lambda b: mp.acosh(mp.sinh(2*r0)/mp.sinh(dist_b(b)))
print("max 2V/sqrt b on (0,1):", max(2*V(b)/mp.sqrt(b) for b in bs_small))
def cb(b):
    d = dist_b(b); eps = mp.sqrt(1 - mp.cosh(d)**2/9)
    Eb = 2*r0*mp.atanh(eps) + eps*(2*r0 - d)
    return 2*V(b) + 2*min(Eb, d + 2*r0)
print("max c(b)/sqrt b on (0,1):", max(cb(b)/mp.sqrt(b) for b in bs_small))
# Sec. S8 numbers
s0 = 4*mp.e**(-6*mp.pi**2)
print("s with pi^2/log(4/s) = 1/6:", s0, "; eps = -4 log sinh(s/2) =", -4*mp.log(mp.sinh(s0/2)), "; 71*eps =", 71*(-4*mp.log(mp.sinh(s0/2))))
print("E_dust/E_ext at large H = 4 pi^2/H_c^2 =", 4*mp.pi**2/mp.mpf('2.457283307908998')**2)
