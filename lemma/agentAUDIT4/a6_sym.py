"""Symbolic checks (sympy): Cor OS1 algebra, Prop 1 [S], weight lemma, omega_x / (1+beta)/2 identities, OS Clifford square."""
import sympy as sp
t, d = sp.symbols('t d', positive=True)
lam = 1 + 2*t
c1 = lambda k: (-1)**k*(lam**k - 1) + 2*t*(k % 2)
tt = sp.Rational(2, 3)
P2, P3 = sp.symbols('P2 P3')
T13 = sum(c1(k).subs(t, tt)*Pk for k, Pk in [(2, P2), (3, P3)]) + c1(0).subs(t, tt) + c1(1).subs(t, tt)*0
print("c1(0..3) at t=2/3:", [sp.nsimplify(c1(k).subs(t, tt)) for k in range(4)])
print("T1_3 - (40/9)[(P2-3P3)+(2/3)P3] =", sp.simplify(c1(2).subs(t, tt)*P2 + c1(3).subs(t, tt)*P3 - sp.Rational(40, 9)*((P2-3*P3) + sp.Rational(2, 3)*P3)))
MON = c1(2).subs(t, tt)*((d-1)*3+4)*P2 + c1(3).subs(t, tt)*((d-1)*3+6)*P3
print("MON_{3,d} - (40/9)[(3d+1)(P2-3P3)+(2d-4)P3] =", sp.simplify(MON - sp.Rational(40, 9)*((3*d+1)*(P2-3*P3) + (2*d-4)*P3)))
u, v = sp.symbols('u v', nonnegative=True)
print("Prop1 [S]: (1+u^2)(1+v^2)-(1+uv)^2 =", sp.factor((1+u**2)*(1+v**2)-(1+u*v)**2), "; (1-uv)^2-(1-u^2)(1-v^2) =", sp.factor((1-u*v)**2-(1-u**2)*(1-v**2)))
b = 2*t - 1
print("beta <= t^2 :  t^2 - (2t-1) =", sp.factor(t**2 - b))
print("sum_{E subset S} beta^|E| 2^-|S| = ((1+beta)/2)^|S| = t^|S| (t>=1/2): (1+beta)/2 =", sp.simplify((1+b)/2))
print("omega_x: 2^-K sum_{E'} beta^|E'| (-1)^{|x cap E'|} = ((1+b)/2)^{K-|x|}((1-b)/2)^{|x|}; (1-b)/2 =", sp.simplify((1-b)/2))
# Theorem M case c=1/t:  t*omega <= (1+t)^k - 1 for k>=1 (Bernoulli); case c=1: (1-t) <= t <= (1+t)^k - 1 for t>=1/2
k = sp.symbols('k', integer=True, positive=True)
print("Bernoulli k=1..6 min over t in (0,1] of (1+t)^k-1-k t:", [sp.minimum((1+t)**kk-1-kk*t, t, sp.Interval(0, 1)) for kk in range(1, 7)])
# Clifford square: Omega_j^2 for symbolic commuting scalars o_b (commuting operators behave like scalars here)
o = sp.symbols('o0 o1 o2', real=True)
sx = sp.Matrix([[0, 1], [1, 0]]); sy = sp.Matrix([[0, -sp.I], [sp.I, 0]]); sz = sp.Matrix([[1, 0], [0, -1]])
Om = o[0]*sx + o[1]*sy + o[2]*sz
print("(sum o_b sigma_b)^2 =", sp.simplify(Om*Om))
# TPA Lemma 3 [OP] eigenvalue cases: (1+2t)^(l+k)-1 - [2t l + t(1-(-1)^k)] >= 0 for l in {0,1}, k=0..8
vals = [sp.minimum(sp.expand((1+2*t)**(l+kk) - 1 - (2*t*l + t*(1-(-1)**kk))), t, sp.Interval(0, 1)) for l in (0, 1) for kk in range(0, 9)]
print("[OP] min over t in [0,1] of eigenvalue slack, l in {0,1}, k=0..8:", vals)
# TPA Lemma 1, t<1/2: (u^2 + 2t^2(1-u^2)) <= (1+u^2)/2  iff t <= 1/2
print("TPA L1 t<1/2 slack (1+u^2)/2 - u^2 - 2t^2(1-u^2) =", sp.factor((1+u**2)/2 - u**2 - 2*t**2*(1-u**2)))
