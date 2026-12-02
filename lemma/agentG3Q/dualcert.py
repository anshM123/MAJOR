"""Dual certificate for G_n-Lin: given unit x_S in W_S, find symmetric Z_S with ||Z_S|| <= t and
 sum_S 2^{|S|} B_S Z_S B_S^T  ==  2 sum_S 2^{|S|} B_S x_S x_S^T B_S^T   (mod V^perp, pairing Tr(Psi X)).
G_n-Lin <=> optimal t <= 1 for every x-tuple."""
import sys, os; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, cvxpy as cp, itertools
from linlib import basis, subsets
def Vbasis(n):
    D = 2**n; out = []
    for a, b in itertools.combinations(range(D), 2):
        for c, d in itertools.combinations(range(D), 2):
            Y = np.zeros((D,D,D,D)); Y[a,b,c,d] = 1; Y[b,a,c,d] = -1; Y[a,b,d,c] = -1; Y[b,a,d,c] = 1
            out.append(Y.transpose(0,2,1,3).reshape(D*D, D*D))
    return out
def solve(xs, n, B, VB):
    Zs = {}; cons = []; t = cp.Variable()
    lhs = 0; rhs = 0
    for S in subsets(n):
        Bs = B[S].numpy(); d = Bs.shape[1]
        Z = cp.Variable((d, d), complex=True); Zs[S] = Z
        cons += [Z == Z.T, cp.bmat([[t*np.eye(d), Z], [Z.H, t*np.eye(d)]]) >> 0]
        lhs = lhs + 2**len(S) * (Bs @ Z @ Bs.T)
        x = xs[S]; rhs = rhs + 2 * 2**len(S) * (Bs @ np.outer(x, x) @ Bs.T)
    for Psi in VB:
        cons.append(cp.sum(cp.multiply(Psi, lhs - rhs)) == 0)
    prob = cp.Problem(cp.Minimize(t), cons); prob.solve(solver='SCS', eps=1e-8, max_iters=200000)
    return t.value
if __name__ == '__main__':
    n = int(sys.argv[1]); B = basis(n); VB = Vbasis(n); rng = np.random.default_rng(0)
    for trial in range(int(sys.argv[2])):
        xs = {}
        for S in subsets(n):
            d = B[S].shape[1]; x = rng.standard_normal(d) + 1j*rng.standard_normal(d); xs[S] = x/np.linalg.norm(x)
        print('random x-tuple: optimal t =', solve(xs, n, B, VB), flush=True)
