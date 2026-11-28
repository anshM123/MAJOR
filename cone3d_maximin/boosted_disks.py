"""d=3 obstruction to a common (joint-maximin) slice for crossing regions.

Background: Poincare AdS4.  Time-odd perturbation: the momentum mode of the (boosted) black brane,
delta g_tx = c z  (i.e. z^{-2} * c z^3), an exact solution of the linearised vacuum Einstein equations
(first order in the boost of a boosted black brane), so NEC holds.
The HRT surface of a disk of radius R on t=0 is the hemisphere displaced in time by tau, where (CONE3D_MAXIMIN.md sec. 3.1)
      div_gamma( z^{-2} grad tau ) = div_gamma( h_t^T ),   h_t = c z dx,   tau -> 0 at the boundary,
and the time-odd second-order area gain is T_2 = (1/2) Int z^{-2}|grad tau|^2.
With hemisphere angles (theta, phi), z = R cos(theta):  tau = c R^4 F(theta) cos(phi),
      (sin th sec^2 th F')' - sec^2 th F / sin th = -3 cos th sin^2 th .
Near the boundary F = A u^3 + O(u^5), u = cos th, so tau = c R A z^3 cos(phi) + O(z^5).
Two equal disks centred at x=0 and x=a (0<a<2R) cross at boundary points p with cos(phi_1) = a/2R = -cos(phi_2),
so their z^3 time coefficients at p are  +-c A a/2 : a common achronal slice containing both HRT surfaces would
need them equal (CONE3D_MAXIMIN.md sec. 2.3, Lemma G).  Hence A != 0  =>  no common slice, at first order in c.
Exact solution (checked with sympy below): F = sin(th) cos(th)^3 / 4, so A = 1/4.
Run: python3 -I boosted_disks.py
"""
import numpy as np
from scipy.integrate import solve_bvp, quad

th0, ub = 1e-3, 1e-3
th1 = np.arccos(ub)

def rhs(th, y):
    F, P = y                      # P = sin th sec^2 th F'
    s, c = np.sin(th), np.cos(th)
    return np.vstack([P*c*c/s, F/(c*c*s) - 3*c*s*s])

def bc(ya, yb):
    # theta->0: F ~ a theta, P ~ sin th F' ~ theta a = F ;  theta->pi/2: F_u = 3F/u  =>  P = -3F/u^3 (sin th ~ 1)
    return np.array([ya[1] - ya[0], yb[1] + 3*yb[0]/ub**3])

th = np.linspace(th0, th1, 4001)
sol = solve_bvp(rhs, bc, th, np.zeros((2, th.size)), tol=1e-10, max_nodes=200000)
print('solve_bvp:', sol.message)
u = np.array([0.02, 0.01, 0.005, 0.002])
F = sol.sol(np.arccos(u))[0]
print('F/u^3 near boundary (-> A):', dict(zip(u, F/u**3)))
A = (F/u**3)[-1]
Fp = lambda t: sol.sol(t)[1]/(np.sin(t)/np.cos(t)**2)
T2 = (np.pi/2)*quad(lambda t: (Fp(t)**2 + sol.sol(t)[0]**2/np.sin(t)**2)*np.sin(t)/np.cos(t)**2, th0, th1, limit=400)[0]
# check of the first-variation identity Int <h_t, grad tau> = Int z^-2 |grad tau|^2  (both / (c^2 R^6), phi-integrated)
lin = np.pi*quad(lambda t: np.sin(t)*np.cos(t)**2*Fp(t) + np.cos(t)*sol.sol(t)[0], th0, th1, limit=400)[0]
print(f'A = {A:.6f}   =>  tau = {A:.6f} c R z^3 cos(phi) + O(z^5)')
print(f'T_2(disk) = {T2:.6f} c^2 R^6 ;  linear term Int<h,grad tau> = {lin:.6f} c^2 R^6 (should equal 2 T_2 = {2*T2:.6f})')
for a in [0.5, 1.0, 1.5]:
    print(f'equal disks R=1, centres 0 and {a}: z^3 time coefficients at the crossing point: {A*a/2:+.5f} c, {-A*a/2:+.5f} c')

import sympy as sp
t = sp.symbols('t')
Fx = sp.sin(t)*sp.cos(t)**3/4
res = sp.diff(sp.sin(t)/sp.cos(t)**2*sp.diff(Fx, t), t) - Fx/(sp.cos(t)**2*sp.sin(t)) + 3*sp.cos(t)*sp.sin(t)**2
print('sympy residual of F = sin cos^3/4:', sp.simplify(res))
T2x = sp.pi/2*sp.integrate(sp.simplify((sp.sin(t)*sp.diff(Fx,t)**2 + Fx**2/sp.sin(t))/sp.cos(t)**2), (t, 0, sp.pi/2))
print('exact T_2(disk) / (c^2 R^6) =', sp.nsimplify(sp.simplify(T2x)), '=', float(T2x))
