"""Top-sector single-point inequality on the diagonal family:  2*3^n |t_0| <= sum_k 3^{z(k)} |t_k|  for t in V_diag.
By symmetry (S_3 per site, S_n) the LP certificate can be taken radial. Reduced LP on Sym^n(C^2)."""
import sys, numpy as np, itertools
from math import comb
from scipy.optimize import linprog
r = np.array([[-0.5, 1.5],[0.5, 0.5]])   # per-site R in basis (delta_0, u = delta_1+delta_2+delta_3)
def sym_matrix(n):
    # basis e_z = sum over placements of z copies of delta_0 and n-z of u  (z = number of zeros)
    # action of r^{(x)n} on e_z: coefficient of e_z' via generating polynomial
    M = np.zeros((n+1, n+1))
    for z in range(n+1):
        # product over sites: z sites start in delta_0, n-z in u
        # delta_0 -> -1/2 delta_0 + 1/2 u ; u -> 3/2 delta_0 + 1/2 u
        poly = np.array([1.0])  # coefficients in number of delta_0 in image
        for _ in range(z): poly = np.convolve(poly, [0.5, -0.5])     # index = #delta_0: [u-coef, d0-coef]
        for _ in range(n-z): poly = np.convolve(poly, [0.5, 1.5])
        # poly[k] counts terms with k delta_0s; sum over placements of e_z: coefficient of e_k is poly[k] * C(n,z)/C(n,k)
        for k in range(n+1): M[k, z] = poly[k]*comb(n, z)/comb(n, k)
    return M
for n in list(range(1, 9)) + [12, 16, 24, 32]:
    M = sym_matrix(n); eta = (-1)**(n-1); Pi = (np.eye(n+1) + eta*M)/2
    # c = sum gamma_z e_z (radial, value gamma_z at each point with z zeros);  delta_0 = e_n
    # constraint Pi (gamma - delta) = 0 ; minimise s with |gamma_z| <= s * 3^{z-n}/2
    nv = n+2; A_eq = np.hstack([Pi, np.zeros((n+1,1))]); b_eq = Pi[:, n].copy()
    A_ub = []; b_ub = []
    for z in range(n+1):
        for sg in (1,-1):
            row = np.zeros(nv); row[z] = sg; row[-1] = -3.0**(z-n)/2; A_ub.append(row); b_ub.append(0)
    c = np.zeros(nv); c[-1] = 1
    res = linprog(c, A_ub=np.array(A_ub), b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=[(None,None)]*nv, method='highs')
    print(f'n={n}: s* = {res.fun:.10f}  gamma*3^(n-z)*2 =', np.round(res.x[:-1]*2*3.0**(n-np.arange(n+1)), 4) if n <= 6 else '')
