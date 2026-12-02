"""Symbolic checks of the weight algebra (d = 3 and general d, k = d-1)."""
import sympy as sp
u, v, k, r = sp.symbols('u v k r', positive=True)
val = u/(u + v/k) + v/(v + u/k)          # m_a/x_b + m_b/x_a with x_{ab,a} = m_b + m_a/k
gap = sp.simplify(2*k/(k+1) - val)
print('general-d gap:', sp.factor(gap))
print('d=3 gap:', sp.factor(gap.subs(k, 2)))
