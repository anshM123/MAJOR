# LP: max S1 - S2 over symmetric probability measures mu on patterns (by |B|=b) with all Fourier coeffs f_J >= 0.
import numpy as np, sys
from scipy.optimize import linprog
from math import comb
def kraw(n, j, b):  # chi_J(B) summed: for |J|=j, |B|=b: average over J of (-1)^{|J cap B|} = K_j(b)/C(n,j)
    return sum((-1)**t * comb(b, t) * comb(n-b, j-t) for t in range(j+1))
for n in range(1, 13):
    # variables: w_b = mu(|B|=b) total mass at level b
    # f_j (for |J|=j) = sum_b w_b * kraw(n,j,b)/comb(n,j)
    F = np.array([[kraw(n, j, b)/comb(n, j) for b in range(n+1)] for j in range(n+1)])
    obj = -(n*F[1] - comb(n, 2)*F[2]) if n >= 2 else -(n*F[1])
    A_ub = -F[1:]; b_ub = np.zeros(n)
    res = linprog(obj, A_ub=A_ub, b_ub=b_ub, A_eq=np.ones((1, n+1)), b_eq=[1], bounds=[(0, None)]*(n+1))
    print(n, "LP max S1-S2 =", round(-res.fun, 6), " w =", np.round(res.x, 4))
